from compute import *
import zipfile
import platform,scipy,psutil

def verify():
    checks=0;computed=0;unavailable=0;maximum=0.
    for r in IDX.itertuples():
        d=aligned(r.scan_id)
        for m in MODELS:
            partition=[]
            for scope in ["global"]+STATES+TRANS:
                p=file(m,r.scan_id,scope)
                with np.load(p) as result:
                    t=scope_index(d[m],scope)
                    np.testing.assert_array_equal(result["t"],t)
                    assert int(result["n"])==len(t)
                    if scope!="global":partition.extend(t)
                    if str(result["status"])=="computed":
                        v=result["values"];healthy=result["flag"]==0
                        assert v.shape==(3003,21)
                        np.testing.assert_allclose(v[healthy,:16].sum(1),v[healthy,-1],rtol=0,atol=1e-9)
                        maximum=max(maximum,float(np.max(abs(v[healthy,:16].sum(1)-v[healthy,-1]))))
                        matrix=OUT/m/"subject_matrices"/(r.scan_id+"_"+scope+".npz")
                        with np.load(matrix) as mat:
                            np.testing.assert_allclose(mat["matrices"],pair_matrices(v),atol=0,rtol=0,equal_nan=True)
                        computed+=1
                    else:
                        assert len(t)<CFG["minimum_pairs"]
                        unavailable+=1
                    checks+=1
            np.testing.assert_array_equal(sorted(partition),scope_index(d[m],"global"))
    checksums={str(p.relative_to(ROOT)):sha(p) for p in sorted((ROOT/"reference/phyid").glob("*.py"))}
    dump(OUT/"audit/verification.json",dict(scopes=checks,computed=computed,unavailable=unavailable,max_reconstruction_error=maximum,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,reference_hashes=checksums))
    print("Verified",checks,computed,unavailable,maximum)
if __name__=="__main__":verify()
