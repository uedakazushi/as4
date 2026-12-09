from pathlib import Path
import json,functools
from flint import nmod_poly,nmod_mat
p=1009;a=[int(s)for s in Path('work/3965_trace_probe.txt').read_text().splitlines()];tt=[int(s)for s in Path('work/3981_tangent_probe.txt').read_text().splitlines()];assert len(a)==54 and len(tt)==48;F=nmod_poly(a[:6]+[1],p);A=[nmod_poly(a[6+6*i:12+6*i],p)for i in range(8)];T=[nmod_poly(tt[6*i:6*i+6],p)for i in range(8)];assert T[0]==nmod_poly([1],p)
def mul(a,b):return (a[0]*b[0]%F,(a[0]*b[1]+a[1]*b[0])%F)
@functools.cache
def mon(e):
 z=(nmod_poly([1],p),nmod_poly([],p))
 for i,n in enumerate(e):
  for k in range(n):z=mul(z,(A[i],T[i]))
 return z
D=json.loads(Path('work/3957_Pzero_M4_data.json').read_text())
for j,poly in enumerate(D['polynomials']):
 z=[nmod_poly([],p),nmod_poly([],p)]
 for ex,pa,num,den in poly:
  c=int(num)*pow(int(den),-1,p)%p
  for k in range(3):c=c*pow(D['point'][k],pa[k],p)%p
  v=mon(tuple(ex[:8]));z=[(z[i]+c*v[i])%F for i in range(2)]
 assert not z[0]and not z[1],j
B=json.loads(Path('work/3958_Pzero_M4_closure.json').read_text())['quotient_basis_exponents'];cols=[]
for ex in B:
 v=mon(tuple(ex));cols.append([int(v[i][j])for i in range(2)for j in range(6)])
M=nmod_mat([[cols[j][i]for j in range(12)]for i in range(12)],p);det=int(M.det());assert det;rep={'status':'PASS_GF_DUALNUMBER12_ALL49_RELATIONS_AND_SURJECTIVE','scope':'GF control only, no characteristic-zero adoption. Positive det will certify surjectivity after QQ identities validated.','prime':p,'point':[2,3,7],'basis_monomial_exponents':B,'nonzero_surjectivity_determinant':det};Path('work/3984_dualnumber_GF_surjection.json').write_text(json.dumps(rep,indent=2)+'\n');print(rep['status'],det)
