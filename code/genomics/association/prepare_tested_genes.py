"""BEDTools gene-body overlaps for every eligible genotype partition.

Uses valid prepared raw loci, without reading invalidated fitted associations.
Genes without tested variants are outside this gene-body annotation universe.
Overlaps identify positional candidates, not causal genes. Run on Slurm.
"""
from pathlib import Path
from collections import Counter,defaultdict
import argparse,csv,gzip,hashlib,json,subprocess
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--chrom',type=int,required=True);a=p.parse_args();assert 1<=a.chrom<=19
src=Path(f'work/association/primary/chr{a.chrom}')
out=Path(f'work/tested-genes/chr{a.chrom}');out.mkdir(parents=True,exist_ok=True)
gene_source=Path('work/annotation/genes.tsv')
provenance=json.loads(Path('work/annotation/provenance.json').read_text())
assert provenance['assembly']=='GRCm39' and provenance['publisher_checksum_verified']
assert hashlib.sha256(gene_source.read_bytes()).hexdigest()==provenance['sha256']['genes.tsv']
genes=pd.read_csv(gene_source,sep='\t',dtype={'chrom':str});genes=genes[genes.chrom==str(a.chrom)]
assert len(genes)>0
with (out/'genes.bed').open('w') as f:
 for r in genes.itertuples():f.write(f'{r.chrom}\t{r.start-1}\t{r.end}\t{r.gene_id}\n')
locus_counts=Counter()
with gzip.open(src/'loci.tsv.gz','rt') as source,(out/'variants.bed').open('w') as target:
 for row in csv.DictReader(source,delimiter='\t'):
  assert int(row['chrom'])==a.chrom
  pos=int(row['pos']);pid=row['full_pattern'];locus_counts[pid]+=1
  target.write(f'{a.chrom}\t{pos-1}\t{pos}\t{pid}\n')
command=['bedtools','intersect','-a',str(out/'variants.bed'),'-b',str(out/'genes.bed'),'-wa','-wb']
counts=Counter()
with (out/'bedtools.stderr.log').open('w') as log:
 process=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log,text=True)
 for line in process.stdout:
  columns=line.rstrip().split('\t');assert len(columns)==8
  counts[(columns[7],columns[3])]+=1
 assert process.wait()==0
with gzip.open(out/'gene_full_pattern_counts.tsv.gz','wt') as f:
 writer=csv.writer(f,delimiter='\t');writer.writerow(['gene_id','full_pattern','n_variants'])
 writer.writerows((gene,pid,n) for (gene,pid),n in sorted(counts.items()))
summaries=[]
for model in pd.read_csv(src/'test_counts.tsv',sep='\t').itertuples():
 mapping=pd.read_csv(src/model.phenotype/'pattern_mapping.tsv',sep='\t')
 lookup=dict(zip(mapping.full_pattern,mapping.tested_pattern));assert len(lookup)==len(mapping)
 grouped=Counter()
 for (gene,pid),n in counts.items():
  if pid in lookup:grouped[(gene,lookup[pid])]+=n
 with gzip.open(out/f'{model.phenotype}.gene_partition_counts.tsv.gz','wt') as f:
  writer=csv.writer(f,delimiter='\t');writer.writerow(['gene_id','tested_pattern','n_variants'])
  writer.writerows((gene,pid,n) for (gene,pid),n in sorted(grouped.items()))
 gene_counts=Counter();gene_patterns=Counter()
 for (gene,pid),n in grouped.items():gene_counts[gene]+=n;gene_patterns[gene]+=1
 records=[dict(chrom=a.chrom,gene_id=g,n_tested_variants=n,n_tested_partitions=gene_patterns[g]) for g,n in sorted(gene_counts.items())]
 pd.DataFrame(records,columns=['chrom','gene_id','n_tested_variants','n_tested_partitions']).to_csv(out/f'{model.phenotype}.tested_genes.tsv',sep='\t',index=False)
 summaries.append(dict(phenotype=model.phenotype,chrom=a.chrom,n_tested_genes=len(records),
  n_annotated_genes=len(genes),n_tested_variants=sum(n for pid,n in locus_counts.items() if pid in lookup)))
meta=dict(assembly='GRCm39',ensembl_release=113,annotation='gene body; strand independent',
 coordinate_conversion='GTF 1-based inclusive to BED 0-based half-open; variant [POS-1,POS)',
 bedtools_version=subprocess.check_output(['bedtools','--version'],text=True).strip(),command=command,
 source_hashes={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in [gene_source,src/'loci.tsv.gz',src/'test_counts.tsv']},
 models=summaries,interpretation='Opportunity/background only; no association or enrichment claim')
(out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(summaries))
