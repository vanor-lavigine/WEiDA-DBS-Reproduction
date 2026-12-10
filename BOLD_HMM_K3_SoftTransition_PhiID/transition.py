"""Joint-posterior occurrence, conditional transitions and patient-level tests."""
from fractions import Fraction
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from common import (CFG, PRIVATE, OUT, EDGES, MOTOR, HARD, clinical, roster, improvements,
                    association, csv, save_npz, write_json)


def weights(logxi):
    """Normalize across time in log space, retaining even very small posterior cells."""
    logs = np.asarray(logxi).reshape(-1, 9)
    logw = logsumexp(logs, axis=0)
    active = np.isfinite(logw)
    r = np.zeros_like(logs)
    r[:,active] = np.exp(logs[:,active] - logw[active])
    w = np.exp(logw)
    if np.any((w==0) & active):
        raise FloatingPointError("positive_cell_mass_underflow")
    np.testing.assert_allclose(r[:,active].sum(0),1,atol=1e-10,rtol=0)
    return w, r


def compute(rec, center, segment, ends):
    truth = pd.read_csv(MOTOR / "private/ThreeFrame_K3_Transition.csv").query("method=='hard' and support=='native'")
    truth = truth.set_index(["scan","i","j"]).sort_index()
    index = roster()
    patient = clinical()
    rows, traces, scan_qc = [], [], []
    hard, soft = {}, {}
    sc, tr = rec["clock"].T
    for n, row in index.iterrows():
        ix = np.flatnonzero((sc==n) & ~ends)
        assert len(ix) and np.all(sc[ix]==sc[ix+1]) and np.all(tr[ix]+1==tr[ix+1])
        assert (segment[ix]==segment[ix+1]).all()
        z = rec["path"]
        counts = np.bincount(3*z[ix]+z[ix+1],minlength=9)
        np.testing.assert_array_equal(counts, truth.loc[row.scan_id]["count"].to_numpy())
        if row.condition == "HC":
            continue
        scan = row.scan_id
        xi = rec["xi"][ix]
        logxi = rec["logxi"][ix]
        w,r = weights(logxi)
        np.testing.assert_allclose(w,xi.sum(0).ravel(),atol=1e-11,rtol=1e-12)
        den = len(ix)
        pi = w/den
        source = np.repeat(w.reshape(3,3).sum(1),3)
        prob = np.divide(w,source,out=np.full(9,np.nan),where=source>0)
        np.testing.assert_allclose(prob.reshape(3,3).sum(1)[source[::3]>0],1,atol=1e-12)
        assert abs(w.sum()-den) < 1e-8 and abs(pi.sum()-1) < 1e-8
        q = CFG["support"]
        kish = np.divide(1,(r*r).sum(0),out=np.full(9,np.nan),where=w>0)
        low = (w<q["expected_min"]) | (kish<q["kish_min"])
        hard[scan] = [Fraction(int(v),den) for v in counts]
        soft[scan] = pi
        ident = dict(scan=scan,subject=row.subject,condition=row.condition)
        scan_qc.append(dict(**ident,N=den,low_support_mass=pi[low].sum(),cells_low=int(low.sum()),
                     zero_hard=int((counts==0).sum()),min_W=w.min(),xi_underflows=int((xi==0).sum()),
                     W_error=abs(w.sum()-den),F_error=abs(pi.sum()-1)))
        for a,edge in enumerate(EDGES):
            rows.append(dict(**ident,edge=edge,source=a//3+1,target=a%3+1,N=den,
               hard_count=counts[a], F_hard=counts[a]/den,W=w[a],F_soft=pi[a],source_mass=source[a],
               P_soft=prob[a],n_Kish=kish[a],max_r=r[:,a].max(),low_support=low[a],
               support_quality="low_support" if low[a] else "adequate",log_W=logsumexp(logxi.reshape(-1,9)[:,a])))
        traces.append(pd.DataFrame(dict(**ident,segment=segment[ix],center_tr=tr[ix]+1,
             next_center_tr=tr[ix]+2,embedding_row_0=ix,source_hard=z[ix]+1,target_hard=z[ix+1]+1)))
        save_npz(PRIVATE/"scans"/(scan+".npz"),x=center[ix],y=center[ix+1],xi=xi,logxi=logxi,
                 r=r,pi=pi,hard_edge=3*z[ix]+z[ix+1],hard_count=counts,low=low,center_row=ix)
    edges = pd.DataFrame(rows)
    trace = pd.concat(traces,ignore_index=True)
    assert len(trace)==8536 and len(edges)==450
    assert trace.groupby("condition").size().to_dict()=={"OFF":4434,"ON":4102}
    csv(edges,PRIVATE/"scan_transitions.csv")
    csv(edges[["scan","subject","condition","source","target","source_mass","P_soft"]],PRIVATE/"conditional_P.csv")
    csv(trace,PRIVATE/"time_pairs.csv")
    scan_qc = pd.DataFrame(scan_qc)
    csv(scan_qc,PRIVATE/"scan_support.csv")
    pooled = edges.groupby(["condition","edge"],as_index=False).agg(
        scans=("scan","size"), N=("N","sum"), hard_count=("hard_count","sum"), W=("W","sum"),
        mean_F_hard=("F_hard","mean"),mean_F_soft=("F_soft","mean"),mean_P_soft=("P_soft","mean"),
        low_support_scans=("low_support","sum"),median_Kish=("n_Kish","median"))
    pooled["pooled_F_hard"] = pooled.hard_count / pooled.N
    pooled["pooled_F_soft"] = pooled.W / pooled.N
    csv(pooled,OUT/"transition_by_condition.csv")
    csv(pooled[["condition","edge","mean_P_soft"]],OUT/"conditional_P_by_condition.csv")
    deltas = {}
    tests = []
    ys = improvements(patient,CFG["statistics"]["endpoints"])
    patients = patient[["patient_id","on_scan_id","off_scan_id"]].copy()
    for endpoint,score in ys.items():
        patients[endpoint] = score
    for method,lookup in [("hard",hard),("soft",soft)]:
        differences = [[float(u-v) for u,v in zip(lookup[p.on_scan_id],lookup[p.off_scan_id])]
                       for p in patient.itertuples()]
        delta = np.asarray(differences)
        np.testing.assert_allclose(delta.sum(1),0,atol=1e-12)
        patients[[method+"_"+name for name in EDGES]] = delta
        test = association(delta,EDGES,ys,method)
        if method=="hard":
            published = pd.read_csv(HARD)
            published["feature"] = [EDGES[3*(i-1)+j-1] for i,j in zip(published.source,published.target)]
            keys=["endpoint","feature"]
            a,b = [frame.set_index(keys).sort_index() for frame in (test,published)]
            assert a.index.equals(b.index)
            np.testing.assert_allclose(a[["rho","p_perm","holm9"]],b[["rho","p_perm","p_holm9"]],atol=1e-12,rtol=0)
        tests.append(test)
    csv(patients,PRIVATE/"patient_changes.csv")
    combined = pd.concat(tests,ignore_index=True)
    csv(combined,OUT/"transition_motor_all.csv")
    csv(combined.query("family=='soft'"),OUT/"soft_transition_motor_45.csv")
    csv(combined.query("feature=='S3→S2'"),OUT/"S3S2_hard_soft.csv")
    write_json(OUT/"transition_qc.json",dict(n_scans=50,events=len(trace),hard_tests_verified=45,
              max_W_error=float(scan_qc.W_error.max()),max_F_error=float(scan_qc.F_error.max()),
              low_cells=int(edges.low_support.sum()),zero_mass_cells=int((edges.W==0).sum()),
              min_W=float(edges.W.min()),underflows=int(scan_qc.xi_underflows.sum()),
              low_support_mass=scan_qc.low_support_mass.describe().to_dict()))
    print(pooled[pooled.edge=="S3→S2"].to_string(index=False))
    print(combined.query("feature=='S3→S2' or holm9<0.05").to_string(index=False))
