"""Read-only Linux extraction worker. Launched from prepare_s400.py on the source mirror."""
import base64
import gzip
import hashlib
import io
import json
import os
import shutil
import struct
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


def nifti_header(stream):
    raw = stream.read(348)
    order = "<" if struct.unpack("<i",raw[:4])[0] == 348 else ">"
    def field(fmt, off):
        return struct.unpack_from(order+fmt, raw, off)
    if field("i",0)[0]!=348 or raw[344:348]!=b"n+1\x00" or field("h",254)[0]<=0:
        raise ValueError("Expected single-file NIfTI1 with explicit sform")
    dims=field("8h",40)
    slope,inter=field("ff",112)
    if slope==0 or not math.isfinite(slope): slope,inter=1,0
    if not math.isfinite(inter): raise ValueError("Nonfinite intensity intercept")
    affine=[list(field("4f",off)) for off in (280,296,312)] + [[0,0,0,1]]
    return dict(shape=dims[1:dims[0]+1],type=field("h",70)[0],endian=order,
                offset=int(field("f",108)[0]),slope=slope,inter=inter,affine=affine)


def dtype(h):
    codes={2:"u1",4:"i2",8:"i4",16:"f4",64:"f8",256:"i1",512:"u2",768:"u4",1024:"i8"}
    return np.dtype(h["endian"]+codes[h["type"]])


def atlas_grid(h):
    volume, header=ATLAS
    dest_shape=tuple(h["shape"][:3])
    aligned=dest_shape==volume.shape and np.allclose(h["affine"],header["affine"],rtol=0,atol=1e-5)
    if not aligned:
        from scipy.ndimage import affine_transform
        transform=np.linalg.solve(header["affine"],h["affine"])
        volume=affine_transform(volume,transform[:3,:3],transform[:3,3],
            output_shape=dest_shape,order=0,mode="constant",cval=0,prefilter=False)
    ids=volume.ravel(order="F")
    idx=np.flatnonzero(ids)
    codes=ids[idx].astype(int)
    counts=np.bincount(codes,minlength=401)[1:]
    if len(counts)!=400 or counts.min()<=0: raise ValueError("Atlas coverage missing parcels")
    return idx,codes,counts,aligned


def load_atlas():
    data=base64.b64decode(CFG["atlas"])
    if hashlib.sha256(data).hexdigest()!=CFG["atlas_sha"]: raise ValueError("Atlas hash mismatch")
    with gzip.GzipFile(fileobj=io.BytesIO(data)) as z:
        h=nifti_header(z)
        z.seek(h["offset"])
        v=np.frombuffer(z.read(np.prod(h["shape"])*dtype(h).itemsize),dtype(h)).reshape(h["shape"],order="F")
    if h["slope"]!=1 or h["inter"]!=0 or not np.array_equal(np.unique(v),np.arange(401)):
        raise ValueError("Unexpected parcel atlas encoding")
    return v,h


def echo(record):
    print(json.dumps(record,allow_nan=False),flush=True)


def extract(row):
    key,source,n=row["key"],Path(row["path"]),row["n"]
    if not source.is_relative_to(Path(CFG["mirror"])) or "space-MNI152NLin2009cAsym_res-2_desc-preproc_bold_basic36_sm6" not in source.name:
        raise ValueError("Wrong source space or derivative")
    # Hash compressed source bytes. In this extraction the second read also verifies gzip integrity.
    digest=hashlib.sha256()
    with source.open("rb") as fp:
        for data in iter(lambda: fp.read(4*1024**2),b""): digest.update(data)
    with gzip.open(source,"rb") as fp:
        h=nifti_header(fp)
        if len(h["shape"])!=4 or int(h["shape"][3])!=n: raise ValueError("Frame count mismatch")
        fp.seek(h["offset"])
        idx,codes,total,aligned=atlas_grid(h)
        supported=np.zeros(len(codes),dtype=bool)
        dt=dtype(h); size=int(np.prod(h["shape"][:3]))*dt.itemsize
        sums=np.empty((n,400))
        for i in range(n):
            data=fp.read(size)
            if len(data)!=size: raise ValueError("Short NIfTI")
            values=np.frombuffer(data,dtype=dt)[idx].astype(float)
            if h["slope"]!=1 or h["inter"]!=0:
                values=values*h["slope"]+h["inter"]
            if not np.isfinite(values).all(): raise ValueError("Nonfinite cortical signal")
            supported |= values!=0
            sums[i]=np.bincount(codes,weights=values,minlength=401)[1:]
        fp.read()  # include CRC verification
    support=np.bincount(codes[supported],minlength=401)[1:]
    if np.min(support)<1: raise ValueError("Unsupported ROI")
    means=sums/support
    if np.min(np.ptp(means,axis=0))<=0 or not np.isfinite(means).all(): raise ValueError("Invalid parcel means")
    return dict(key=key,bold_sha256=digest.hexdigest(),bytes=source.stat().st_size,
        header=h,grid="identical" if aligned else "nearest",counts=total.tolist(),support=support.tolist(),
        roi_bytes=base64.b64encode(zlib.compress(means.astype("<f8").tobytes(),1)).decode())


def run():
    root=Path(CFG["mirror"])
    if not root.is_dir(): raise FileNotFoundError(root)
    if CFG["mode"]=="inventory":
        csvs=[str(p.relative_to(root)) for arm in ("active","sham")
              for p in (root/("bids_"+arm)/"derivatives/fmripost").rglob("*schaefer400*.csv")]
        import importlib.util
        echo(dict(py=sys.executable,version=sys.version.split()[0],modules={m:bool(importlib.util.find_spec(m)) for m in ("numpy","scipy","nibabel")},
                  referenced=len(CFG["rows"]),available=sum(Path(r["path"]).is_file() for r in CFG["rows"]),
                  absent=[r["key"] for r in CFG["rows"] if not Path(r["path"]).is_file()],existing_tables=csvs))
        return
    global ATLAS, np, math
    import math,numpy as np
    ATLAS=load_atlas()
    if CFG["workers"]==1:
        for row in CFG["rows"]: echo(extract(row))
    else:
        with ProcessPoolExecutor(CFG["workers"]) as pool:
            for result in pool.map(extract,CFG["rows"]): echo(result)

if __name__=="__main__": run()
