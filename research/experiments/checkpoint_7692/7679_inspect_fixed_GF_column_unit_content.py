from pathlib import Path
from flint import nmod_poly
import json,runpy,time
A=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix']('/tmp/as4-research/7665_fixed_kappa5_GF_p1000000007_matrix.bin.gz');p=A['prime'];factors=[nmod_poly(F,p)for F in A['known_linear_factors']];records=[];hist={}
for col in A['columns']:
 G=nmod_poly([],p);before=-1
 for F in col['polynomial_coefficients']:
  before=max(before,len(F)-1)
  if F:G=G.gcd(nmod_poly(F,p))
  if G.degree()==0:break
 originalg=G;valuations=[]
 for S in factors:
  n=0
  while G:
   q,r=divmod(G,S)
   if r:break
   G=q;n+=1
  valuations.append(n)
 removed=sum(valuations);hist[removed]=hist.get(removed,0)+1;records.append({'key':col['key'],'role':col['role'],'maximum_degree':max(map(len,col['polynomial_coefficients']))-1,'common_polynomial_degree':int(originalg.degree()),'common_known_unit_valuations':valuations,'remaining_unknown_gcd_degree':int(G.degree()),'known_unit_degree_removed':removed})
r=dict(status='GF_COLUMN_COMMON_KNOWN_UNIT_CONTENT_DIAGNOSTIC',histogram=hist,maximum_degree_before=max(c['maximum_degree']for c in records),maximum_degree_after_known_unit_content_removal=max(c['maximum_degree']-c['known_unit_degree_removed']for c in records),records=records,scope='Finite-field column gcd diagnostic only; no source/target membership or characteristic-zero claim.')
Path('work/7679_actual_GF_column_unit_content_diagnostic.json').write_text(json.dumps(r,indent=2)+'\n');print(r['histogram'],r['maximum_degree_before'],r['maximum_degree_after_known_unit_content_removal'],flush=True)
