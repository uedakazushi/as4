from pathlib import Path
from flint import nmod_poly
import json,runpy,time
A=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix']('/tmp/as4-research/7665_fixed_kappa5_GF_p1000000007_matrix.bin.gz');p=A['prime'];factors=[nmod_poly(F,p)for F in A['known_linear_factors']];records=[];total=0;known=0;after=-1
for row,w in enumerate(A['word_rows']):
 G=nmod_poly([],p)
 for col in A['columns']:
  F=col['polynomial_coefficients'][row]
  if F:G=G.gcd(nmod_poly(F,p))
  if G.degree()==0:break
 assert G;originalg=G;total+=int(G.degree());val=[]
 for S in factors:
  n=0
  while G:
   q,r=divmod(G,S)
   if r:break
   G=q;n+=1
  val.append(n)
 known+=sum(val);before=max(len(c['polynomial_coefficients'][row])-1 for c in A['columns']);after=max(after,before-int(originalg.degree()));records.append(dict(word=w,gcd_coefficients=[int(x)for x in originalg.coeffs()],degree=int(originalg.degree()),known_factor_valuations=val,unknown_gcd_degree=int(G.degree()),maximum_original_cell_degree=before))
r=dict(status='GF_COMMON_ROW_POLYNOMIAL_FACTOR_DIAGNOSTIC_ONLY',total_row_gcd_degree=total,known_row_gcd_degree=known,remaining_unknown_row_gcd_degree=total-known,maximum_cell_degree_after_row_division=after,records=records,scope='Finite-field row factor diagnostics only. Exact common row division preserves source membership over a coefficient domain without inverting the factor; characteristic-zero division needs exact QQ verification.');Path('work/7687_fixed_GF_common_row_polynomial_factors.json').write_text(json.dumps(r,indent=2)+'\n');print(total,known,total-known,after,flush=True)
