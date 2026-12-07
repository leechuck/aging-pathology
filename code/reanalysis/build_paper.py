from pathlib import Path
import subprocess,shutil
p=Path(__file__).resolve().parents[2];o=p/'code/results/reanalysis'
# Refresh manuscript displays from the generated extension and genomics outputs.
figures=p/'paper/figures/extensions';figures.mkdir(parents=True,exist_ok=True)
for name in ['age_components','lesion_pairs','relative_age_comparison','functional_linkage']:
 source=p/'code/results/extensions/figures'/f'{name}.pdf'
 assert source.exists(),f'Missing extension display; run the extension report stage: {source}'
 shutil.copy2(source,figures/source.name)
gen_figures=p/'paper/figures/genomics';gen_figures.mkdir(parents=True,exist_ok=True)
for name in ['Abcc6_pathology','SJL_lymphoma','gwas_calibration']:
 source=p/'code/results/genomics/figures'/f'{name}.pdf'
 assert source.exists(),f'Missing genomics display: {source}'
 shutil.copy2(source,gen_figures/source.name)
with (o/'paper_build.log').open('w') as log:
 for command in [['pdflatex','-interaction=nonstopmode','-halt-on-error','main.tex'],['bibtex','main'],['pdflatex','-interaction=nonstopmode','-halt-on-error','main.tex'],['pdflatex','-interaction=nonstopmode','-halt-on-error','main.tex']]:
  subprocess.run(command,cwd=p/'paper',stdout=log,stderr=subprocess.STDOUT,check=True)
print('Built paper/main.pdf')
