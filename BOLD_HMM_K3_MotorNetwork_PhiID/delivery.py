"""Check report tables against CSV numbers and validate public/private separation."""
from shared import *
from PIL import Image
import re, subprocess
import warnings
from reports import pv,ci,num,NAMES
def main():
    start=time.perf_counter()
    check(lockcheck()==get(OUT/'Freeze.json')['files'],'immutable inputs')
    readme=ROOT/'Run.md'
    check(readme.is_file(),'run record')
    md=sorted(REP.glob('*.md'))
    check(len(md)==8,'report count')
    expect=['Motor_ROI_Definition','Motor_ROI_Pair_Mapping','Network_Pair_Counts','Network_PhiID_Descriptive',
      'Network_PhiID_Paired_ON_OFF','Network_PhiID_Specificity','Network_PhiID_Motor_Association',
      'Network_PhiID_S3S2_Association','Network_Conditional_MI','Network_Conditional_MI_Motor',
      'Network_Atom_Dependence','Network_Spatial_Reference','Network_LeaveOneRegion_Out']
    for name in expect:
        check(len(read(OUT/(name+'.csv')))>0,name)
    check(get(OUT/'Network_QC.json')['status']=='verified','QC')
    rows=0
    for name in md+[readme]:
        txt=name.read_text(encoding='utf-8')
        for url in re.findall(r'\]\(([^)]+)\)',txt):
            check((name.parent/url).is_file(),f'broken {url}')
        for line in txt.splitlines():
            if line.startswith('| 组 | 指标 |'):
                head=[s.strip() for s in line.strip('|').split('|')]
            if not line.startswith(tuple('| '+g+' |' for g in GN)):
                continue
            cells=[s.strip() for s in line.strip('|').split('|')]
            if len(cells)<8 or cells[1] not in AT+list('ABCD'):
                continue
            values=dict(zip(head,cells,strict=True))
            g,h=cells[:2]
            clinical='终点' in values
            if h in AT:
                file=('Network_PhiID_S3S2_Association' if values.get('终点')=='ΔF32' else
                    'Network_PhiID_Motor_Association' if clinical else 'Network_PhiID_Paired_ON_OFF')
            else:
                file='Network_Conditional_MI_Motor' if clinical else 'Network_Conditional_MI'
            z=tables[file]
            z=z[(z.feature==h)&(z.network_group==g)]
            if clinical:
                z=z[z.endpoint.map(NAMES)==values['终点']]
            check(len(z)==1,line)
            r=z.iloc[0]
            check(values['置换 p']==pv(r.p_permutation),line)
            for k,v in values.items():
                if k.startswith('Holm'):
                    check(pv(r[k.lower()])==v,line)
            if clinical:
                check(values['ρ [95% CI]']==num(r.rho)+' '+ci(r,3),line)
                check(values['留一 ρ 范围']==f'{r.loo_rho_min:+.3f} 至 {r.loo_rho_max:+.3f}',line)
            else:
                check(values['平均 Δ [95% CI]']==num(r.mean_delta,5)+' '+ci(r,5) and values['dz']==num(r.Cohen_dz,3),line)
                check(values['OFF']==f'{r.mean_OFF:.5f}' and values['ON']==f'{r.mean_ON:.5f}',line)
            rows+=1
    check(rows>=300,'summary number coverage')
    principal=(REP/'MotorNetwork_PhiID_Main_Report.md').read_text(encoding='utf-8')
    check(len(re.findall(r'^## \d+　',principal,flags=re.M))==10,'ten questions')
    for text in ['0.5487','0.0812','0.1624','0.054225','0.09163','99.74','98.08','0.153','332/450']:
        check(text in principal,text)
    for file,n in [('network_phi_scan',3200),('network_mi_scan',1800),('network_phi_patient_delta',3200),
                   ('network_cmi_scan',800),('bilateral_sets',10000)]:
        check(len(read(P/(file+'.csv')))==n,file)
    fig_index=read(OUT/'Figure_Index.csv')
    figures=list(FIG.glob('*.png'))
    private=list((P/'figures').glob('*.png'))
    check(len(figures)==31 and len(private)==4 and sorted(x.name for x in figures)==sorted(fig_index.PNG),'figures')
    for file in figures+private:
        with Image.open(file) as im:
            check(min(im.size)>1700 and im.info['dpi'][0]>299,file)
            im.verify()
    pdf=FIG/'MotorNetwork_PhiID_Figures.pdf'
    info=subprocess.check_output(['pdfinfo',str(pdf)],cwd=ROOT).decode(errors='replace')
    check(re.search(r'Pages:\s+31\b',info) and b'/Subtype /Image' not in pdf.read_bytes(),'PDF vector check')
    previews=P/'pdf_proof'
    previews.mkdir(exist_ok=True)
    subprocess.run(['pdftoppm','-scale-to','660','-png',str(pdf),str(previews/'p')],check=True)
    renders=list(previews.glob('p-*.png'))
    check(len(renders)==31,'render count')
    for path in renders:
        with Image.open(path) as im:
            rgb=np.asarray(im.convert('RGB'))
            check((rgb<180).mean()>.003,'empty page')
    git=['git','-c','safe.directory='+REPO.as_posix()]
    check(subprocess.run(git+['check-ignore','-q',ROOT.name+'/private/analysis.npz'],cwd=REPO).returncode==0,'private ignored')
    check(not subprocess.check_output(git+['ls-files','--',ROOT.name+'/private'],cwd=REPO),'tracked private files')
    check(not subprocess.check_output(git+['diff',CFG['reference'],'--',BASE.name],cwd=REPO),'frozen Git files')
    public=[p for p in ROOT.rglob('*') if p.is_file() and P not in p.parents and '__pycache__' not in p.parts and p.name!='Delivery_SHA256.csv']
    names=set(read(CLIN)[['patient_id','on_scan_id','off_scan_id']].to_numpy().ravel())
    for path in public:
        if path.suffix in ['.csv','.json','.md','.yaml','.py']:
            txt=path.read_text(encoding='utf-8-sig')
            check(all(str(n) not in txt for n in names if len(str(n))>3),'identifier in '+path.name)
        check(path.suffix in ['.py','.json','.csv','.md','.yaml','.pdf','.png'] or path.name=='.gitignore',str(path))
    csv([dict(file=x.relative_to(ROOT).as_posix(),bytes=x.stat().st_size,sha256=sha(x)) for x in sorted(public)],OUT/'Delivery_SHA256.csv')
    print('Verified',rows,'report rows,',len(md),'reports, 31 PNG + 31 vector pages, 4 local-only figures,',len(public),'public files before inventory')
    stage('delivery',start)
if __name__=='__main__':
    tables={p.stem:read(p) for p in OUT.glob('*.csv') if 'Association' in p.name or 'Paired' in p.name or 'Conditional_MI' in p.name}
    main()
