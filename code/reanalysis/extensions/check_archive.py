"""Verify an extracted extension archive before rerunning it."""
from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[3];m=json.loads((R/'EXTENSION_MANIFEST.json').read_text())
for name,h in m.items():
 p=R/name
 if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise SystemExit('Hash mismatch: '+name)
print(f'Verified {len(m)} archived payload files.')
