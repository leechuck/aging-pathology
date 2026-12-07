"""Verify and replay an isolated candidate archive in the current Python environment."""
from pathlib import Path
import zipfile,json,hashlib,tempfile,subprocess,sys
r=Path(__file__).resolve().parents[2];archive=r/'reproducibility/genetic-candidates.zip';target=Path(tempfile.mkdtemp(prefix='genetic-replay-',dir=r/'publication'))
with zipfile.ZipFile(archive) as z:
 manifest=json.loads(z.read('GENETIC_CANDIDATES_MANIFEST.json'))
 for name,h in manifest.items():
  assert not Path(name).is_absolute() and '..' not in Path(name).parts
  b=z.read(name);assert hashlib.sha256(b).hexdigest()==h
  dest=target/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(b)
 outputs=['Abcc6_genotypes.tsv','candidate_mice.tsv','Abcc6_pathology_by_strain.tsv','candidate_model_gates.tsv','lymphoma_mice.tsv','lymphoma_term_mapping.tsv','lymphoma_by_strain.tsv','lymphoma_diagnoses.tsv','candidate_validation.json']
 expected={n:hashlib.sha256((target/'code/results/genomics'/n).read_bytes()).hexdigest() for n in outputs}
subprocess.run([sys.executable,str(target/'code/genomics/run_candidates.py')],cwd=target,check=True,stdout=subprocess.DEVNULL)
for n,h in expected.items():assert hashlib.sha256((target/'code/results/genomics'/n).read_bytes()).hexdigest()==h,n
print('Isolated replay: 8 result tables and validation JSON match byte-for-byte; all payload hashes passed.')
