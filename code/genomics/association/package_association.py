"""Build and verify standalone genome-wide association reproducibility archive."""
from pathlib import Path
import hashlib, json, zipfile

R = Path(__file__).resolve().parents[3]
files = []
for folder in [
    "code/genomics/association",
    "code/results/genomics/association",
    "code/results/genomics/ibex-status",
    "code/data/genomics/metadata",
    "literature/genetics/methods",
]:
    p = R / folder
    if p.exists():
        files.extend(
            f for f in p.rglob("*")
            if f.is_file() and "__pycache__" not in f.parts and f.suffix not in (".pyc", ".log")
        )
for name in [
    "code/results/genomics/figures/gwas_calibration.pdf",
    "code/results/genomics/figures/gwas_calibration.png",
    "code/results/genomics/Abcc6_genotypes.tsv",
    "review/GENETIC_ASSOCIATION_RESULTS.md",
    "review/IBEX_GENETICS_STATUS.md",
    "literature/genetics/INDEX.md",
]:
    f = R / name
    if f.exists():
        files.append(f)

files = sorted(set(files))
manifest = {str(f.relative_to(R)): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
out = R / "reproducibility/genetic-association.zip"
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for f in files:
        z.write(f, str(f.relative_to(R)))
    z.writestr("GENETIC_ASSOCIATION_MANIFEST.json", json.dumps(manifest, indent=2, sort_keys=True) + "\n")

with zipfile.ZipFile(out) as z:
    assert z.testzip() is None
    for name, digest in manifest.items():
        assert hashlib.sha256(z.read(name)).hexdigest() == digest, name

out.with_suffix(".sha256").write_text(hashlib.sha256(out.read_bytes()).hexdigest() + "  " + out.name + "\n")
size_mb = out.stat().st_size / 1e6
assert size_mb < 50.0, f"Archive exceeds Overleaf 50 MiB limit: {size_mb:.2f} MB"
print(f"Association archive: {len(files)} payload files, {size_mb:.2f} MB; all hashes verified.")
