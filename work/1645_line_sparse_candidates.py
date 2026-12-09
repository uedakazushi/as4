import json,time,itertools,sympy as s
from pathlib import Path
from flint import nmod_mat
start=time.monotonic();prime=73;out=[];pairs=list(itertools.combinations(range(12),2))
for path in Path('work/1641_line_probes').glob('*.json'):
 x=json.loads(path.read_text());N=[[s.Rational(c)for c in row]for row in x['kernel']];n=len(N[0]);K=[[0]*144 for _ in range(n)]
 for row,(a,b)in zip(N,pairs):
  for k,co in enumerate(row):K[k][12*a+b]=int(co.p)%prime*pow(int(co.q),-1,prime)%prime;K[k][12*b+a]=-K[k][12*a+b]%prime
 found=[];count=0
 for supportsize in (3,4):
  for supp in itertools.combinations(range(n),supportsize):
   for signs in itertools.product((1,-1),repeat=supportsize-1):
    values=(1,)+signs;flat=[sum(v*K[k][j]for k,v in zip(supp,values))%prime for j in range(144)];B=nmod_mat(6,6,[flat[12*a+b]for a in range(6)for b in range(6)],prime);count+=1
    if B.rank()!=6 or nmod_mat(12,12,flat,prime).rank()!=6:continue
    C=s.zeros(12)
    for row,(a,b)in zip(N,pairs):C[a,b]=sum(row[k]*v for k,v in zip(supp,values));C[b,a]=-C[a,b]
    if C[:6,:6].det()==0 or C.rank()!=6:continue
    found.append({'support':supp,'values':values});print('EXACT_RANK6',path.stem,supp,values,'elapsed',time.monotonic()-start,flush=True)
    if len(found)>=8:break
   if len(found)>=8:break
  if len(found)>=8:break
 print('SPARSE_DONE',path.stem,'tested',count,'found',len(found),'elapsed',time.monotonic()-start,flush=True);out.append({'model':path.stem,'tested':count,'candidates':found})
 Path('work/1645_line_sparse_candidates_report.json').write_text(json.dumps(out,indent=2)+'\n')
