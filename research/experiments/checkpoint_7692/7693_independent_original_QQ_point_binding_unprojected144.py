from pathlib import Path
from fractions import Fraction
from flint import nmod_poly,nmod_mat
import json,gzip,hashlib,struct,runpy,time
start=time.monotonic();A=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix']('/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_matrix.bin.gz');R=json.load(open('work/7691_unprojected144_GF_export_report.json'));assert A['raw_sha256']==R['output_raw_sha256']and(A['kappa'],A['rows'],A['sources'],A['targets'])==(5,144,634,3);h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);P=A['prime'];old=json.load(open('work/7467_exact_virtual_point_operator_cache.json'));polys=[[nmod_poly(F,P)for F in c['polynomial_coefficients']]for c in A['columns']];checks=0;points=[]
def qm(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
for c in [c for c in old['cases']if c['kappa']==5 and c['tau']in[7,11,13]]:
 path=c['base_point_cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==c['base_point_compressed_sha256'];K,T,ns,nt,C,words=decodepoint(path);assert(K,ns,nt)==(5,634,3);assert[c['key']for c in A['columns']]==list(C);sfu=[(a+b*T)%P for a,b in A['known_linear_factors']];assert all(sfu);values=[]
 for col,F in zip(A['columns'],polys):
  scale=1
  for f,e in zip(sfu,col['known_unit_scale_exponents']):scale=scale*pow(f,e,P)%P
  row=[]
  for i,w in enumerate(A['word_rows']):
   expected=qm(C[col['key']].get(w,0))*scale%P;observed=int(F[i](T));assert observed==expected,(T,col['key'],w);checks+=1;row.append(observed)
  values.append(row)
 source_rank=nmod_mat(values[:ns],P).rank();aug_rank=nmod_mat(values,P).rank();assert(source_rank,aug_rank)==(144,144);points.append({'tau':T,'source_rank':source_rank,'augmented_rank':aug_rank});print('UNPROJECTED144_ORIGINAL_QQ_POINT_PASS',T,checks,flush=True)
assert checks==275184;report=dict(status='PASS_UNPROJECTED144_GF_ALL_ORIGINAL_QQ_POINT_BINDINGS',matrix_raw_sha256=A['raw_sha256'],independent_GF_cell_values=checks,points=points,seconds=time.monotonic()-start,scope='Three actual exact original QQ points and complete source/target role binding only; no characteristic-zero row restriction equivalence or source membership theorem.');Path('work/7693_unprojected144_independent_point_binding.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
