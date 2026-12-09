from pathlib import Path
import json,runpy,time
from flint import nmod_mat,nmod_poly
start=time.monotonic();A=runpy.run_path('work/7671_fixed_GF_trace_codec_and_audit.py')['decode_trace']('/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_module_trace.bin.gz');p=A['prime'];B=A['basis'];m=A['rows'];d=[max((len(F)-1 for F in c['values']),default=-1)for c in B];assert set(d)<={0,1};ones=[i for i,x in enumerate(d)if x==1];zeros=[i for i,x in enumerate(d)if x==0];assert len(ones)==124
for i in range(m):
 for j in range(m):
  F=B[j]['values'][i]
  if i in zeros:assert F==([1]if i==j else[]),(i,j,F)
  elif i!=j:assert len(F)<=1
  else:assert len(F)==2 and F[-1]==1
negative_constant=nmod_mat([[(-B[j]['values'][i][0])%p if B[j]['values'][i]else 0 for j in ones]for i in ones],p);det=negative_constant.charpoly();content,factors=det.factor();r=dict(status='FINITE_FIELD_SATURATED_INDEX_DETERMINANT_FACTORIZATION_DIAGNOSTIC',prime=p,presentation='C0_unprojected144',index_degree=int(det.degree()),unit_degree_pivots=len(zeros),factors=[{'coefficients':[int(x)for x in F.coeffs()],'multiplicity':int(e),'degree':int(F.degree())}for F,e in factors],seconds=time.monotonic()-start,scope='Finite-field canonical weak-Popov determinant only. No characteristic-zero exceptional value, root or source membership theorem.');Path('work/7703_GF_saturated_source_obstruction_factorization.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
