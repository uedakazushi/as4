"""GF discovery of bounded polynomial multipliers, never a proof."""
from pathlib import Path
src=Path('work/2376_expand_filtered_polynomial_matrix.py').read_text()
exec(compile(src[:src.index('matrix=[];right=[]')],'work/2376_module_setup','exec'))
import os
D=int(os.environ.get('FILTERED_MODULE_DEGREE','4'));G=8
source_dicts=[{}for j in columns];target_dicts=[{}for q in targets]
for i in range(len(modrows)):
 entries=[col[i]for col in columns]+[col[i]for col in rhs];common=B.polynomial_one
 for c in entries:common=common*(c.den//common.gcd(c.den))
 for j,c in enumerate(entries):
  poly=c.real*(common//c.den);out=source_dicts[j]if j<len(columns)else target_dicts[j-len(columns)]
  for (e,),co in poly.to_dict().items():out[(i,int(e))]=co
print('POLYNOMIAL_MODULE_ROW_SCALED',D,'SECONDS',time.monotonic()-start,flush=True)
sources=[{(i,e+k):c for(i,e),c in q.items()}for q in source_dicts for k in range(D+1)]
targets_all=[{(i,e+k):c for(i,e),c in q.items()}for q in target_dicts for k in range(G+1)]
monomials=sorted({m for q in sources+targets_all for m in q});lookup={m:j for j,m in enumerate(monomials)}
def row(q):
 out=[0]*len(monomials)
 for m,c in q.items():out[lookup[m]]=int(c.numerator)*pow(int(c.denominator),-1,p)%p
 return out
print('GF_POLYNOMIAL_MODULE_MATRIX',len(sources),len(monomials),'SECONDS',time.monotonic()-start,flush=True)
E,rank=nmod_mat([row(q)for q in sources],p).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)]
tt=[row(q)for q in targets_all];coef=nmod_mat([[q[j]for j in piv]+[0]*(E.nrows()-rank)for q in tt],p);rem=nmod_mat(tt,p)-coef*E;results=[]
for h in range(3):
 nn,nullity=nmod_mat([[int(rem[h*(G+1)+k,j])for k in range(G+1)]for j in range(rem.ncols())],p).nullspace();vectors=[[int(nn[k,j])for k in range(G+1)]for j in range(nullity)];results.append({'target':h,'multiplier_nullity':nullity,'modular_vectors':vectors})
 print('GF_ONLY_MULTIPLIER_DISCOVERY',h,'NULLITY',nullity,'SECONDS',time.monotonic()-start,flush=True)
report={'status':'GF_DISCOVERY_ONLY_NOT_PROOF','degree':D,'multiplier_degree':G,'rows':len(sources),'monomials':len(monomials),'rank':rank,'results':results,'elapsed_seconds':time.monotonic()-start}
Path(f'work/2380_filtered_module_D{D}.json').write_text(json.dumps(report,indent=2)+'\n')
