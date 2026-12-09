import os,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parent
if __name__=="__main__":
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
    for stage in ["audit","fit","stability","clinical","validate","report","verify"]:
        subprocess.run([sys.executable,str(root/(stage+".py"))],cwd=root,check=True,env=env)
