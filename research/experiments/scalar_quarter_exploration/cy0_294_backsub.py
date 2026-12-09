"""Recover five exact rational witnesses from the sparse triangular system."""
import json,time,re
from pathlib import Path
import flint
start=time.monotonic();B=flint.fmpq_mpoly_ctx.get(['x','y']);x,y=B.gens();Z=B.constant(0);O=B.constant(1);loc={'x':x,'y':y,'Q':flint.fmpq}
def parse(t):
 t=re.sub(r'(?<![A-Za-z0-9_])(\d+)/(\d+)',r'Q(\1,\2)',t.replace('^','**'));p=eval(t,{'__builtins__':{}},loc);return p if isinstance(p,flint.fmpq_mpoly)else B.constant(p)
data=json.load(open('work/294_sparse_normalized_triangular.json'));rows=[(r['column'],{int(k):parse(v)for k,v in r['row'].items()})for r in data['pivots']];sol={}
for step,(j,row)in enumerate(reversed(rows)):
 N=[row.get(165+k,Z)for k in range(5)];D=O
 for c,p in row.items():
  if c==j or c>=165 or c not in sol:continue
  NN,DD=sol[c];pg=p.gcd(DD);p=p/pg;DD=DD/pg
  g=D.gcd(DD);u=D/g;v=DD/g;N=[n*v-p*nn*u for n,nn in zip(N,NN)];D=D*v
  for n in N:
   g=g.gcd(n)
   if g.is_constant():break
  if not g.is_constant():N=[n/g for n in N];D=D/g
 p=row[j];g=p
 for n in N:
  g=g.gcd(n)
  if g.is_constant():break
 N=[n/g for n in N];D=D*(p/g);lc=D.leading_coefficient();N=[n/lc for n in N];D=D/lc;sol[j]=(N,D)
 if step%5==0:print('BACKSUB',step,'Ddegree',D.total_degree(),'Nterms',sum(len(n)for n in N),'seconds',time.monotonic()-start,flush=True)
Path('work/294_rational_witness.json').write_text(json.dumps({str(j):{'numerators':list(map(str,N)),'denominator':str(D)}for j,(N,D)in sol.items()},indent=2)+'\n')
common=O
for N,D in sol.values():common=common*(D/common.gcd(D))
print('COMMON_DEGREE',common.total_degree(),'TERMS',len(common),flush=True);print('COMMON_FACTORS',common.factor(),flush=True)
Path('work/294_polynomial_witness.json').write_text(json.dumps({'multiplier':str(common),'witness':[[str(n*(common/sol[j][1]))for n in sol[j][0]]if j in sol else ['0']*5 for j in range(165)]},indent=2)+'\n');print('BACKSUB_SUCCESS',time.monotonic()-start,flush=True)
