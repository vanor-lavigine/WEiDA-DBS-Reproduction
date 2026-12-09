import subprocess
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
if __name__=="__main__":
    for script in sorted((ROOT/"scripts").glob("[0-9][0-9]_*.py")):
        subprocess.run([sys.executable,str(script)],cwd=ROOT,check=True)
    print(ROOT/"reports/BOLD_HMM_PhiID_Main_Report.md")
