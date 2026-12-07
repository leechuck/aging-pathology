"""Compatibility entry point; use verified, resumable downloads only."""
from pathlib import Path
import subprocess,sys
r=Path(__file__).resolve().parents[2]
raise SystemExit(subprocess.call([sys.executable,str(r/'code/genomics/fetch_verified.py'),str(r/'code/data/genomics/metadata/download_manifest.json'),str(r/'code/data/genomics')]))
