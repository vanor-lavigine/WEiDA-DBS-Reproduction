"""Assemble verified tTiS visits, 78 cortical BOLD columns, FD, and workbook outcomes."""
import base64
import csv
import hashlib
import io
import json
import re
from pathlib import Path
import os

import numpy as np
import openpyxl
import pandas as pd

ROOT = Path(__file__).resolve().parent
WS = Path(os.environ["HMM_SOURCE_WORKSPACE"])
PRIVATE = ROOT / "private"
SOURCES = WS / "WEiDA_Independent_20261207"
ARCHIVE = WS / "WEiDA-raw-audit-private-20261116"
ARMS = ("active", "sham")
VISITS = ("PRE", "DURING_EARLY", "DURING_LATE", "POST", "POST60")
SUBSCALES = ("rigidity", "bradykinesia", "axial", "tremor")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def audit_file(path, records, role):
    digest = sha(path)
    records.append(dict(role=role, path=str(path), sha256=digest))
    return digest


def write_scores(patients, hashes):
    archive = ARCHIVE / "source105_evidence.json"
    audit_file(archive, hashes, "105 evidence archive")
    records = json.loads(archive.read_text("utf-8-sig"))["source_file_records"]
    original, = [k for k in records if k.endswith("/TI-PD.xlsx")]
    payload = base64.b64decode(records[original]["data_bytes_b64"])
    digest = hashlib.sha256(payload).hexdigest()
    assert digest == records[original]["sha256"]
    hashes.append(dict(role="clinical workbook bytes", path=original, sha256=digest))
    w = openpyxl.load_workbook(io.BytesIO(payload), read_only=True, data_only=True)
    notes = [r[0] for r in w.worksheets[2].values if r[0]]
    assert any("pre代表run-01" in line for line in notes)
    assert any("post代表run-04" in line for line in notes)
    assert any("post60代表run-05" in line for line in notes)
    assert any("A代表真刺激，S代表假刺激" in line for line in notes)
    first, second = [list(s.values) for s in w.worksheets[:2]]
    source = {}
    def subject(label):
        assert isinstance(label, str) and re.fullmatch(r"s\d{2}", label)
        return "sub-" + label[1:]
    def enter(s, arm, visit, ep, item, sheet, row, col):
        assert isinstance(item, (int, float)) and np.isfinite(item) and item >= 0
        key = s, arm, visit, ep
        assert key not in source
        source[key] = (float(item), sheet+"!"+openpyxl.utils.get_column_letter(col+1)+str(row))
    for line, row in enumerate(first[2:], 3):
        for index, arm in enumerate(ARMS):
            start = 8*index
            if row[start] is None:
                continue
            assert first[0][start] == "AS"[index]
            for v, visit in enumerate(("PRE", "POST", "POST60")):
                col = start+1+v*2
                assert first[0][col].upper() == visit and first[1][col:col+2] == ("总分", "慢抖僵")
                for k, ep in enumerate(("total", "bradykinesia_tremor_rigidity")):
                    enter(subject(row[start]), arm, visit, ep, row[col+k], w.worksheets[0].title, line, col+k)
    for line, row in enumerate(second[3:], 4):
        if row[0] is None:
            continue
        for v, visit in enumerate(("PRE", "POST", "POST60")):
            for index, arm in enumerate(ARMS):
                start = 1+12*v+6*index
                assert second[0][start] == visit and second[1][start] == "AS"[index]
                assert second[2][start+1:start+5] == ("僵直", "迟缓", "中轴", "震颤")
                for k, ep in enumerate(SUBSCALES, 1):
                    enter(subject(row[0]), arm, visit, ep, row[start+k], w.worksheets[1].title, line, start+k)
    assert {k[0] for k in source} == patients and len(source) == 11*2*3*6
    mismatches = 0
    for s in sorted(patients):
        for arm in ARMS:
            for v in ("PRE", "POST", "POST60"):
                expected = sum(source[s,arm,v,k][0] for k in ("bradykinesia","tremor","rigidity"))
                mismatches += expected != source[s,arm,v,"bradykinesia_tremor_rigidity"][0]
    clinical = []
    for (s,arm,v,ep), (score_post, coord_post) in source.items():
        if v == "PRE":
            continue
        score_pre, coord_pre = source[s,arm,"PRE",ep]
        clinical.append(dict(subject=s,contrast=f"{arm}_{v.lower()}",pre_scan=s+"_"+arm+"_run-01",
                             post_scan=s+"_"+arm+("_run-04" if v=="POST" else "_run-05"),
                             endpoint=ep,score_pre=score_pre,score_post=score_post,
                             pre_source_cell=coord_pre,post_source_cell=coord_post))
    df = pd.DataFrame(clinical).sort_values(["contrast","subject","endpoint"])
    assert not df.duplicated(["subject","contrast","endpoint"]).any()
    df.to_csv(PRIVATE/"clinical.csv",index=False)
    return mismatches


def main():
    hashes = []
    paths = {key:PRIVATE/key for key in ("aal78","fd")}
    for folder in paths.values():
        folder.mkdir(parents=True,exist_ok=True)
    roster = SOURCES/"results/tIPD/manifest.tsv"
    inventory = SOURCES/"inventory.json"
    match = ARCHIVE/"source105_native_ti_all.json"
    axis = SOURCES/"AAL78_Order.csv"
    for path in [roster, inventory, match, axis]:
        audit_file(path, hashes,"audit")
    inv = {r["key"]:r for r in json.loads(inventory.read_text("utf8"))["records"] if r["cohort"]=="tIPD"}
    m = json.loads(match.read_text("utf-8-sig"))
    verified = {(r["subject"],r["arm"],int(r["run"])):r for r in m["BIDS_native_matches"]}
    labels = pd.read_csv(axis).roi.tolist()
    assert len(labels)==len(set(labels))==78
    (PRIVATE/"rois_AAL78.txt").write_text("\n".join(labels)+"\n",encoding="utf8")
    records = []
    for row in pd.read_csv(roster,sep="\t").itertuples():
        scan = row.key
        s,arm,run = scan.split("_")
        run = int(run.split("-")[1])
        entry = inv[scan]
        native = verified[s,"bids_"+arm,run]
        assert native["evidence_status"]=="EXPECTED_STAGE_UNIQUE" and native["bids_source"]==entry["bold"]
        n = int(row.raw_frames)
        assert row.offset == 0 and n == 214 and row.T==n
        assert row.tr==entry["tr"]==2.25 and entry["frames"]==n
        inp = SOURCES/Path(row.input)
        assert audit_file(inp, hashes, "105 AAL source")==row.sha256
        fd = np.array([float(val) if val not in ("n/a","",None) else np.nan for val in entry["fd"]])
        assert fd.shape==(n,) and np.isfinite(fd[1:]).all() and np.all(fd[1:]>=0)
        np.save(paths["fd"]/(scan+".npy"),fd)
        source = paths["aal78"]/(scan+".csv")
        with inp.open(encoding="utf-8-sig",newline="") as origin, source.open("w",encoding="utf8",newline="") as output:
            reader=csv.reader(origin)
            columns=next(reader)
            assert len(columns)==len(set(columns))
            assert [k for k in columns if k in labels]==labels
            ix=[columns.index(k) for k in labels]
            writer=csv.writer(output)
            writer.writerow(labels)
            for i,values in enumerate(reader):
                assert int(values[0])==i
                writer.writerow([values[j] for j in ix])
            assert i+1==n
        x=pd.read_csv(source).to_numpy()
        assert x.shape==(n,78) and np.isfinite(x).all() and (np.ptp(x,axis=0)>0).all()
        records.append(dict(scan=scan,subject=s,condition=arm+"_"+VISITS[run-1],tr=row.tr,path=str(source),
                            offset=0,physical_n=n,fd_path=str(paths["fd"]/(scan+".npy")),
                            source_sha256=row.sha256,roi_sha256=sha(source),fd_sha256=sha(paths["fd"]/(scan+".npy")),
                            native_stage=run,original_fd_source=entry["assets"]["confounds"][0]))
    scans=pd.DataFrame(records).sort_values("scan")
    assert len(scans)==110 and scans.scan.is_unique and scans.subject.nunique()==11
    assert (scans.groupby("condition").size()==11).all()
    mismatch=write_scores(set(scans.subject), hashes)
    clinical=pd.read_csv(PRIVATE/"clinical.csv")
    assert (set(clinical.pre_scan)|set(clinical.post_scan))<=set(scans.scan)
    scans.to_csv(PRIVATE/"scans_AAL78.csv",index=False)
    pd.DataFrame(hashes).to_csv(PRIVATE/"source_sha256.csv",index=False)
    print(f"AAL78 {len(scans)} scans, {len(clinical)} patient-contrast-endpoints. Composite arithmetic discrepancies in {mismatch}/66 visits.")

if __name__=="__main__": main()
