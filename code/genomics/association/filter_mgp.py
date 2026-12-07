"""Standard bcftools MGP filtering; FI masking precedes complete-call selection."""
from pathlib import Path
import argparse,subprocess,json

def filtering(source,output,samples=None,region=None):
 output=Path(output);output.parent.mkdir(parents=True,exist_ok=True);part=output.with_name(output.name+'.part')
 commands=[['bcftools','view','-v','snps','-m2','-M2','-f','PASS','-Ou']]
 if samples:commands[0]+= ['-S',str(samples)]
 if region:commands[0]+= ['-r',str(region)]
 commands[0].append(str(source))
 commands += [ ['bcftools','+setGT','-Ou','--','-t','q','-n','.','-i','FMT/FI!=1 | FMT/FI="." | GT="het"'],['bcftools','view','-i','COUNT(GT="mis")==0 && COUNT(GT="alt")>0 && COUNT(GT="ref")>0','-Ou'],['bcftools','annotate','-x','INFO,^FORMAT/GT','-Ob','-o',str(part)] ]
 procs=[];previous=None
 for command in commands:
  print(json.dumps(command),flush=True)
  p=subprocess.Popen(command,stdin=previous,stdout=subprocess.PIPE if command is not commands[-1] else None)
  if previous:previous.close()
  previous=p.stdout;procs.append(p)
 codes=[p.wait() for p in procs]
 if any(codes):raise RuntimeError(f'Pipeline failed: {codes}')
 part.replace(output);subprocess.run(['bcftools','index','-f',str(output)],check=True)
 output.with_suffix('.commands.json').write_text(json.dumps(commands,indent=2)+'\n')

def fixture(folder):
 folder=Path(folder);folder.mkdir(parents=True,exist_ok=True);src=folder/'fixture.vcf'
 header='##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##FILTER=<ID=PASS,Description="Pass">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=FI,Number=1,Type=Integer,Description="Confidence">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF\n'
 lines=[['0/0:1','1/1:1','0/1:1','0/0:0','./.:1','1/1:0'],['0/0:1']*3+['1/1:1']*3,['0/0:1']*6,['0/0:1']*3+['1/1:1']*2+['1/1:.']]
 src.write_text(header+''.join('1\t'+str(100+i)+'\t.\tA\tG\t50\tPASS\t.\tGT:FI\t'+'\t'.join(x)+'\n' for i,x in enumerate(lines)))
 out=folder/'fixture.bcf';filtering(src,out)
 actual=subprocess.check_output(['bcftools','query','-f','%POS[\t%GT]\n',str(out)],text=True)
 assert actual=='101\t0/0\t0/0\t0/0\t1/1\t1/1\t1/1\n',actual
 print('PASS: low FI, missing FI, heterozygous, missing and monomorphic calls are excluded; valid site retained.',flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--fixture');p.add_argument('--source');p.add_argument('--output');p.add_argument('--samples');p.add_argument('--region');a=p.parse_args()
 if a.fixture:fixture(a.fixture)
 else:filtering(a.source,a.output,a.samples,a.region)
