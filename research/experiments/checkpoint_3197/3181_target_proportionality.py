from pathlib import Path
prefix=Path('work/3172_fraction_free_generic_planes.py').read_text().split(';active=set(')[0];exec(compile(prefix+'\n','native_sources','exec'))
for i,p in enumerate(targets):
 for j,q in enumerate(targets[:i]):
  if p/p.leading_coefficient()==q/q.leading_coefficient():print('EXACT_QQ_TARGET_SCALAR_PROPORTIONAL',i,j,p.leading_coefficient()/q.leading_coefficient(),flush=True)
from flint import nmod_mat
sub=list(g);sub[-2]=ctx.constant(3);sub[-1]=ctx.constant(5);vals=[p.compose(*sub)for p in targets];mm=sorted(set(m for p in vals for m in p.monoms()));where={m:i for i,m in enumerate(mm)};A=nmod_mat(len(mm),len(vals),1000000007)
for j,p in enumerate(vals):
 for m,c in p.to_dict().items():A[where[m],j]=int(c.numerator)*pow(int(c.denominator),-1,1000000007)%1000000007
R,r=A.rref();print('GF_TARGET_RANK',r,flush=True)
