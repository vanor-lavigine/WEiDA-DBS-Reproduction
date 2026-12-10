"""Link original GPi motor-score items to both acquired stimulation conditions."""
from pathlib import Path
import os
import base64
import csv
from hashlib import sha256
import io
import json
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parent
WS = Path(os.environ["HMM_SOURCE_WORKSPACE"])
P = ROOT/'private'
MODULE = WS/'WEiDA-Behavior-ON-OFF/BOLD_Microstate_STN_Original_Scores/scripts'
sys.path.insert(0,str(MODULE))
from score_sources import PRIMARY_FILE, SECONDARY_FILE, ITEM_NAMES, DOMAINS, read_primary, read_secondary, normalize_person
from identity_audit import demographics, normalized_date

SOURCE_AUDIT = WS/'WEiDA-raw-audit-private-20261116'
DOMAINS_ALL = dict(total=ITEM_NAMES,
                   gait_balance=('gait','gait_freezing','postural_stability'),
                   rigidity=DOMAINS['rigidity'],tremor=DOMAINS['tremor'],
                   bradykinesia=DOMAINS['bradykinesia'])
CORE = set(DOMAINS_ALL)
DOMAINS_ALL.update({k:v for k,v in DOMAINS.items() if k not in CORE})

def main():
    evidence = SOURCE_AUDIT/'source105_evidence.json'
    reread = SOURCE_AUDIT/'source105_dbs_roster_check.json'
    scan_file = WS/'RelativePhase-Pipeline/reports/gpi_input_audit.csv'
    primary = WS/PRIMARY_FILE
    secondary = WS/SECONDARY_FILE
    master = WS/'PD-开关机人口学及刺激参数_2023.07.31(1).xlsx'
    src=json.loads(evidence.read_text(encoding='utf-8-sig'))['source_file_records']
    rec,=[v for k,v in src.items() if k.endswith('/code/demographics_Chs.csv')]
    raw=base64.b64decode(rec['data_bytes_b64'],validate=True)
    check=json.loads(reread.read_text(encoding='utf-8-sig'))['rosters']['code/demographics_Chs.csv']
    assert sha256(raw).hexdigest()==rec['sha256']==check['sha256']
    try:
        decoded=raw.decode('utf-8-sig')
    except UnicodeDecodeError:
        decoded=raw.decode('gb18030')
    source=[x for x in csv.DictReader(io.StringIO(decoded)) if x['subject_id'].casefold().startswith('sub-gpi')]
    acquisitions={x['subject_id']:x for x in source}
    assert len(acquisitions)==len(source)==56
    scans=pd.read_csv(scan_file).set_index('scan',verify_integrity=True)
    eligible=set(pd.read_csv(P/'scans_AAL78.csv').subject)
    p,_=read_primary(primary)
    q,_=read_secondary(secondary)
    demo,_=demographics(master)
    p=p[p.target=='GPi']
    q=q[q.target=='GPi']
    assert len(p)==len(q)==56
    assert p.n_items_valid.eq(33).all() and p.medication_state.eq('med_off').all()
    out=[]; audit=[]
    for code,grp in p.groupby('study_code'):
        assert len(grp)==2 and set(grp.dbs_condition)=={'ON','OFF'} and grp.person_key.nunique()==1
        visit={}
        for row in grp.to_dict('records'):
            cond=row['dbs_condition']
            scan='sub-GPI'+cond.lower()+code[3:]
            src=acquisitions[scan]
            assert row['person_key']==normalize_person(src['name_Chs'])
            assert src['DBS_status'].upper()==cond and src['condition'].upper()=='GPI'+cond
            subject=scans.at[scan,'subject']
            dr=demo[demo.study_code==code]
            assert len(dr)==1 and dr.iloc[0].demographic_target=='GPi'
            dmatch=dr.iloc[0].demographic_name_key==row['person_key']
            other=q[(q.study_code==code)&(q.person_key==row['person_key'])&
                    (q.dbs_condition==cond)&(q.medication_state=='med_off')]
            assert len(other)==1
            item={k:int(row['item_'+k]) for k in ITEM_NAMES}
            assert all(0<=v<=4 and v==other.iloc[0]['item_'+k] for k,v in item.items())
            primary_date=normalized_date(row['assessment_date'])
            secondary_date=normalized_date(other.iloc[0].assessment_date)
            if primary_date and secondary_date and primary_date!=secondary_date:
                raise ValueError('Conflicting assessment dates in score workbooks')
            mdate=primary_date or secondary_date
            idate=normalized_date(src['scan'])
            if idate and mdate and idate!=mdate:
                raise ValueError('Discordant assessment-imaging dates on '+scan)
            status='same_day_on_original_roster' if idate and mdate else 'date_unavailable'
            values={name:sum(item[i] for i in ids) for name,ids in DOMAINS_ALL.items()}
            assert values['total']==row['motor_total']==other.iloc[0].motor_total
            assert values['total']==sum(values[k] for k in ('speech','facial_expression','arising','posture',
                                                             'gait_balance','rigidity','bradykinesia','tremor'))
            assert values['tremor']==sum(values[k] for k in ('postural_tremor','kinetic_tremor','rest_tremor'))
            visit[cond]=(scan,status,subject,values)
            audit.append(dict(subject=subject,scan=scan,condition=cond,source_workbook_row=row['source_row'],
                              check_workbook_row=other.iloc[0].source_row,
                              demographic_row=dr.iloc[0].demographic_source_row,
                              n_items=33,primary_score_date=primary_date,secondary_score_date=secondary_date,
                              source_date=mdate,imaging_roster_date=idate,
                              assessment_and_imaging_date=status,
                              matched_scan_identity_and_both_score_tables=True,
                              demographics_name_agrees=dmatch,demographics_target_agrees=True,
                              medication_on_scoring_sheet='med_off',imaging_available=(subject in eligible)))
        off,o,subject,offval=visit['OFF']
        on,n,subject2,onval=visit['ON']
        assert subject==subject2
        for key in DOMAINS_ALL:
            out.append(dict(subject=subject,contrast='ON_minus_OFF',pre_scan=off,post_scan=on,
                            endpoint=key,score_pre=offval[key],score_post=onval[key],
                            endpoint_tier='original_HMM' if key in CORE else 'clinical_subdomain',
                            paired_date_verified=o==n=='same_day_on_original_roster'))
    af=pd.DataFrame(audit)
    df=pd.DataFrame(out)
    assert len(df)==28*len(DOMAINS_ALL) and df.subject.nunique()==28
    df.to_csv(P/'clinical_all_scored.csv',index=False)
    active=df[df.subject.isin(eligible)]
    assert active.subject.nunique()==26
    active.to_csv(P/'clinical.csv',index=False)
    af.to_csv(P/'clinical_audit.csv',index=False)
    result=dict(n_endpoints=len(DOMAINS_ALL),n_scored=df.subject.nunique(),n_imaged=active.subject.nunique(),
                imaged_both_dates_verified=active.loc[active.paired_date_verified,'subject'].nunique(),
                imaged_both_score_names_agree_but_demographic_variant=af.loc[~af.demographics_name_agrees & af.imaging_available,'subject'].nunique())
    (P/'clinical_domain_definition.json').write_text(json.dumps(DOMAINS_ALL,indent=2))
    (P/'clinical_qc.json').write_text(json.dumps(result,indent=2))
    paths=[evidence,reread,scan_file,primary,secondary,master,MODULE/'score_sources.py',MODULE/'identity_audit.py',
           P/'scans_AAL78.csv',P/'scans_Schaefer400.csv']
    pd.DataFrame([dict(path=str(path),sha256=sha256(path.read_bytes()).hexdigest()) for path in paths]).to_csv(
        P/'clinical_input_sha256.csv',index=False)
    print(result)

if __name__=='__main__':
    main()
