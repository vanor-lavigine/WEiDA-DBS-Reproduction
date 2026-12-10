"""Reconcile GPi physical clocks, continuous ROI exports and fMRIPrep motion."""
from pathlib import Path
import os
import csv
import hashlib
import json
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent
WS = Path(os.environ["HMM_SOURCE_WORKSPACE"])
PRIVATE = ROOT/'private'
REMOTE = PRIVATE/'archive'
AUDIT = WS/'RelativePhase-Pipeline/reports/gpi_input_audit.csv'
ROSTER = WS/'WEiDA-raw-audit-private-20261116/dbs_cohort_recheck_20261116/dbs_cohort_roster_private.tsv'
ATLASES = WS/'RelativePhase-Pipeline/configs/atlases'

def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    subjects=pd.read_csv(ROSTER,sep='\t').query("group == 'GPi'")
    visits=pd.read_csv(AUDIT).set_index('scan',verify_integrity=True)
    archive=json.loads((REMOTE/'headers.json').read_text())
    all_scans={rec['scan']:rec for rec in archive}
    assert len(subjects)==subjects.audit_person_id.nunique()==28
    assert set(all_scans)==set(visits.index) and len(visits)==56
    (PRIVATE/'fd').mkdir(exist_ok=True)
    (PRIVATE/'schaefer400').mkdir(exist_ok=True)
    records=[]
    receipts=[dict(path=str(p),sha256=digest(p)) for p in [AUDIT,ROSTER,REMOTE/'headers.json']]
    axes={}
    for atlas,config in [('AAL78','aal78.yaml'),('Schaefer400','atlas400.yaml')]:
        src=ATLASES/config
        names=yaml.safe_load(src.read_text(encoding='utf8'))['roi_labels']
        assert len(set(names))==len(names)==int(''.join(c for c in atlas if c.isdigit()))
        axes[atlas]=names
        (PRIVATE/('rois_'+atlas+'.txt')).write_text('\n'.join(names)+'\n',encoding='utf8')
        receipts.append(dict(path=str(src),sha256=digest(src)))
    unavailable=[]
    for patient in subjects.itertuples(index=False):
        for cond in ['off','on']:
            scan=getattr(patient,cond+'_source_bids_label')
            v=visits.loc[scan]
            item=all_scans[scan]
            assert patient.audit_person_id==v.subject and v.condition==cond
            if v.status!='READY':
                assert all(k not in item for k in ('aal_sha256','s400_sha256','fd'))
                unavailable.append(dict(subject=v.subject,scan=scan,condition=cond.upper(),
                                        reason='missing processed inputs on 105 and A800 mirror',
                                        expected_AAL78=v.source,expected_Schaefer400=item['s400_path'],
                                        expected_fd=item['confounds_path']))
                continue
            fd=np.asarray(item['fd'],float)
            assert fd.shape==(210,) and np.isnan(fd[0]) and np.isfinite(fd[1:]).all() and (fd[1:]>=0).all()
            fdfile=PRIVATE/'fd'/(scan+'.npy')
            np.save(fdfile,fd)
            receipts.append(dict(path=str(fdfile),sha256=digest(fdfile)))
            receipts.append(dict(path=item['confounds_path'],sha256=item['confounds_sha256']))
            aalfile=Path(v.input_path)
            s400file=REMOTE/(scan+'.csv')
            assert digest(aalfile)==v.sha256==item['aal_sha256']
            assert digest(s400file)==item['s400_sha256']
            for atlas,source in [('AAL78',aalfile),('Schaefer400',s400file)]:
                names=axes[atlas]
                receipts.append(dict(path=str(source),sha256=digest(source)))
                raw=pd.read_csv(source,index_col=0,float_precision='round_trip')
                assert [k for k in raw if k in names]==names and raw.columns.is_unique
                x=raw[names].to_numpy()
                assert np.isfinite(x).all() and (x.std(axis=0)>0).all()
                assert np.array_equal(raw.index,np.arange(len(raw)))
                n=len(raw)
                assert n==int(v['T'])
                offset=len(fd)-n
                assert item['initial_nonsteady']==list(range(offset))
                if atlas=='Schaefer400':
                    # Copy only the labelled cortical fields; preserve literal numerical strings.
                    view=PRIVATE/'schaefer400'/(scan+'.csv')
                    with source.open(encoding='utf-8-sig',newline='') as f,view.open('w',encoding='utf8',newline='') as g:
                        reader=csv.reader(f)
                        header=next(reader)
                        index=[header.index(c) for c in names]
                        writer=csv.writer(g)
                        writer.writerow(names)
                        writer.writerows(([row[j] for j in index] for row in reader))
                    reread=pd.read_csv(view,float_precision='round_trip')
                    assert np.array_equal(x,reread.to_numpy())
                    receipts.append(dict(path=str(view),sha256=digest(view)))
                else:
                    view=source
                records.append(dict(atlas=atlas,scan=scan,subject=v.subject,condition=cond.upper(),tr=float(v.TR),
                                    path=str(view),offset=offset,physical_n=len(fd),fd_path=str(fdfile),
                                    frames=n,roi_source_sha256=digest(source),confounds_sha256=item['confounds_sha256']))
    frame=pd.DataFrame(records)
    for atlas,rows in frame.groupby('atlas'):
        assert (rows.groupby('subject').size()==2).all() and rows.scan.nunique()==len(rows)==52
        rows.drop(columns='atlas').to_csv(PRIVATE/('scans_'+atlas+'.csv'),index=False)
    pd.DataFrame(unavailable).to_csv(PRIVATE/'missing_scans.csv',index=False)
    pd.DataFrame(receipts).drop_duplicates().to_csv(PRIVATE/'imaging_input_sha256.csv',index=False)
    print(frame.groupby('atlas').agg(scans=('scan','size'),participants=('subject','nunique'),frames=('frames','sum')))

if __name__=='__main__':
    main()
