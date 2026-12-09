from pathlib import Path
import json,time,os,subprocess
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prime=json.loads(Path('work/3432_large_FFT_prime.json').read_text())['prime'];lift=json.loads(Path('work/3360_lift_PML_odd_popov_CRT_QQ.json').read_text());lines=Path('work/3432_largeprime_M4_probe.out').read_text().splitlines();pp,n,m=map(int,lines[0].split());assert pp==prime and n==7;out={}
for line in lines[1:]:i,j,p=line.split(' ',2);out[int(i),int(j)]=list(map(int,p.strip().strip('[]').split()))
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');checked=0
for i,row in enumerate(lift['weights']):
 for j,text in row:
  poly=fmpq_mpoly(text,ctx);co={int(k[-1]):int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for k,c in poly.to_dict().items()};got=out.get((i,int(j)),[]);assert all(co.get(e,0)==(got[e]if e<len(got)else 0)for e in range(max(max(co,default=-1)+1,len(got))));checked+=1
print('LARGEPRIME_CANONICAL_QQ_PROBE_PASS',checked,time.monotonic()-st,flush=True)
base=Path('work/3377_prepare_run_canonical_prime2.py').read_text();base=base[:base.index("print('TRUE_QQ_COEFFICIENTS_PRIME2_READY'")];base=base.replace('prime=1004535809','prime='+str(prime)).replace('work/3377_PML_canonical_prime2','work/3433_PML_largeprime_M5');exec(compile(base,'trueQQ_largeprime_M5_input','exec'))
print('LARGEPRIME_M5_INPUT_READY',time.monotonic()-st,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
try:
 with open('work/3433_PML_largeprime_M5.log','w')as f:r=subprocess.run(['work/3432_pml_canonical_four_threads','work/3433_PML_largeprime_M5.coo','work/3433_PML_largeprime_M5.out','1665'],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=900)
except subprocess.TimeoutExpired:rec={'status':'TIMEOUT_NO_QQ_CONCLUSION','limit':900}
else:rec={'status':'LARGEPRIME_GF_KERNEL_NOT_QQ_PROOF','returncode':r.returncode}
rec.update(prime=prime,small_canonical_QQ_coefficients_checked=checked,seconds=time.monotonic()-st);Path('work/3433_largeprime_probe_and_M5.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
