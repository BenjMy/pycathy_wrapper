"""Check a pyCATHY installation: compile CATHY and run one hour of its default example."""
from pyCATHY import cathy_tools

simu = cathy_tools.CATHY(dirName="pycathy_check", prj_name="check")
simu.run_preprocessor()
simu.update_parm(TIMPRTi=[1800, 3600])  # output times in seconds
simu.run_processor(IPRT1=2, TRAFLAG=0)

psi = simu.read_outputs("psi")  # pressure heads: one row per output time
if psi.index.max() < 3600:
    raise SystemExit("CATHY stopped before the end, see the messages above.")
print("pyCATHY is correctly installed")
