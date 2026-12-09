import sys
import traceback
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"src"),str(ROOT/"reference")]
from common import OUT,CFG,sha,dump

def execute(step):
    try:
        if step in (1,2):
            from audit_inputs import main
            main(audit_only=step==1)
        elif step==3:
            from gaussian_phiid import validate
            from compute import pilot_run
            validate();pilot_run()
        elif step in (4,5):
            import compute_global_phiid,compute_state_phiid,compute_transition_phiid
            model="singleframe" if step==4 else "threeframe"
            compute_global_phiid.run(model);compute_state_phiid.run(model)
            if step==5:compute_transition_phiid.run()
        elif step==6:
            from statistical_analysis import main
            main()
        elif step==7:
            from surrogate_analysis import main
            main();main(4000,1)
        elif step==8:
            from model_comparison import main
            main()
        elif step==9:
            import diagnostics,generate_report,verify_outputs
            diagnostics.main();verify_outputs.verify();generate_report.main()
    except Exception:
        (OUT/"logs"/f"failure_step_{step}.txt").write_text(traceback.format_exc(),encoding="utf8")
        raise
