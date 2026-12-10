"""Freeze prior to outcome inspection. A rerun verifies the original lock."""
from shared import *
import subprocess
def git(*args):
    return subprocess.check_output(['git','-c','safe.directory='+REPO.as_posix(),*args],cwd=REPO)
def main():
    start=time.perf_counter()
    if (OUT/'Freeze.json').exists():
        print('Existing pre-analysis freeze OK',lockcheck())
        return
    ref=CFG['reference']
    head=git('rev-parse','HEAD').decode().strip()
    check(git('rev-parse',ref).decode().strip()==ref,'unknown frozen revision')
    check(len(list((OLD/'scans').glob('*_PhiID.npz')))==50,'expected 50 archives')
    # All upstream files including reports, source code, per-scan caches and checkpoints.
    baselist=[x for x in BASE.rglob('*') if x.is_file() and '__pycache__' not in x.parts]
    tracked=git('ls-tree','-r',ref,'--',BASE.name,STAB.relative_to(REPO).as_posix()).decode().splitlines()
    checks=0
    for line in tracked:
        meta,path=line.split('\t')
        if path.startswith('"'):
            import ast
            path=ast.literal_eval(path).encode('latin1').decode()
        f=REPO/path
        dat=f.read_bytes()
        def blob(s):
            return hashlib.sha1(b'blob '+str(len(s)).encode()+b'\0'+s).hexdigest()
        check(meta.split()[2] in {blob(dat),blob(dat.replace(b'\r\n',b'\n'))},path)
        checks+=1
    check(checks>15,'git source tree')
    rr=read(ROI)
    roi=rr.roi.to_numpy()
    check(len(set(roi))==78 and np.array_equal(rr.roi_index_zero_based,np.arange(78)),'ROI')
    for k,v in CFG['motor'].items():
        check(np.flatnonzero(roi==k).tolist()==[v],k)
    rr['membership']=np.where(rr.roi.isin(CFG['motor']),'M','O')
    rr['bilateral_name']=rr.roi.str.rsplit('_',n=1).str[0]
    rr['side']=rr.roi.str[-1]
    check(all(set(t.side)=={'L','R'} and len(t)==2 for _,t in rr.groupby('bilateral_name')),'hemispheres')
    a=read(SRC/'ROI_pairs.csv')
    c=read(SRC/'common_pairs.csv')
    check(c.common.all() and c[a.columns].equals(a),'common')
    ij=np.array(np.triu_indices(78,1)).T
    check(np.array_equal(a[['a','b']],ij) and np.array_equal(a.pair_id,np.arange(3003)),'pair IDs')
    for v in ['a','b']:
        check(np.array_equal(a['roi_'+v],roi[a[v]]),'pair ROI')
        a['membership_'+v]=rr.membership.to_numpy()[a[v]]
    a=a.rename(columns={'a':'index_a','b':'index_b'})
    a['network_group']=(a.membership_a+a.membership_b).replace({'OM':'MO'})
    check(a.network_group.value_counts().to_dict()==CFG['pair_counts'],'network sizes')
    csv(rr,OUT/'Motor_ROI_Definition.csv')
    csv(a,OUT/'Motor_ROI_Pair_Mapping.csv')
    csv([{'network_group':g,'pair_count':n,'fraction':n/3003} for g,n in CFG['pair_counts'].items()],OUT/'Network_Pair_Counts.csv')
    files=baselist+[CLIN,ROI,STAB,ROOT/'config.yaml',ROOT/'Protocol.md',ROOT/'freeze.py',ROOT/'shared.py']+list(OUT.glob('*.csv'))
    csv([{'file':x.relative_to(WS).as_posix(),'sha256':sha(x),'bytes':x.stat().st_size} for x in sorted(set(files))],P/'input_sha256.csv')
    js(dict(frozen=now(),reference=ref,checkout_head=head,branch=git('branch','--show-current').decode().strip(),
            git_files_checked=checks,inventory_sha256=sha(P/'input_sha256.csv'),files=len(set(files)),
            configuration_sha256=sha(ROOT/'config.yaml'),protocol_sha256=sha(ROOT/'Protocol.md'),config=CFG),OUT/'Freeze.json')
    print('locked',lockcheck(), 'Git objects',checks,head)
    stage('freeze',start)
if __name__=='__main__':
    main()
