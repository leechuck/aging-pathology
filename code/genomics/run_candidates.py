"""Offline reproduction of the completed candidate analyses; no bulk downloads."""
from pathlib import Path
import subprocess,sys
r=Path(__file__).resolve().parents[2]
for name in ['candidate_prepare.py','lymphoma_prepare.py','candidate_figures.py','validate_candidates.py']:
 subprocess.run([sys.executable,str(r/'code/genomics'/name)],cwd=r,check=True)
