from pathlib import Path
from fractions import Fraction
from flint import nmod_poly,nmod_mat
import json,gzip,hashlib,time
start=time.monotonic();exec(Path('work/7664_fixed_GF_matrix_codec.py').read_text());A=decode_fixed_GF_matrix('/tmp/as4-research/7665_fixed_kappa5_GF_p1000000007_matrix.bin.gz');N=json.load(open('work/7665_actual_fixed_kappa5_GF_matrix_export_native.json'));assert A['raw_sha256']==N['output_raw_sha256']and(A['kappa'],A['rows'],A['sources'],A['targets'])==(5,142,634,3);P=A['prime'];h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);old=json.load(open('work/7467_exact_virtual_point_operator_cache.json'));B2=decode('work/7487_exact_second_virtual_source.bin.gz')[4000000000];checks=0;pointrecords=[];polys=[[nmod_poly(F,P)for F in col['polynomial_coefficients']]for col in A['columns']];words=A['word_rows'];expectedwords=json.load(open('work/7655_fixed_kappa5_exact_lazy142_manifest.json'))['retained_word_rows'];assert words==expectedwords

def qm(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
for c in [c for c in old['cases']if c['kappa']==5 and c['tau']in[7,11,13]]:
 path=c['base_point_cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==c['base_point_compressed_sha256'];K,T,ns,nt,C,pw=decodepoint(path);assert(K,ns,nt)==(5,634,3);roles={'source':set(list(C)[:ns]),'target':set(list(C)[ns:])};sv=[int(F(K,T))for F in sf];assert all(f%P for f in sv)
 def exact(v):
  if v is None:return Fraction(0)
  q,e,F=v;r=q*int(F(K,T))
  for f,a in zip(sv,e):r*=Fraction(f)**a
  return r
 b={int(w):qm(Fraction(q))for w,q in c['virtual_source_values'].items()};b2={w:qm(exact(B2.get(w)))for w in words};p1=sv[4]**2%P;p2=sv[1]**2*sv[3]%P;sfu=[(a+b*T)%P for a,b in A['known_linear_factors']];assert all(sfu);rows=[]
 for col,F in zip(A['columns'],polys):
  key=col['key'];assert key in roles[col['role']];l1=qm(C[key].get(8858374144,0))*pow(p1,-1,P)%P;l2=(qm(C[key].get(8590983424,0))-l1*b.get(8590983424,0))*pow(p2,-1,P)%P;scale=1
  for f,e in zip(sfu,col['known_unit_scale_exponents']):scale=scale*pow(f,e,P)%P
  row=[]
  for i,w in enumerate(words):
   expected=(qm(C[key].get(w,0))-l1*b.get(w,0)-l2*b2[w])%P;observed=int(F[i](T));assert observed==expected*scale%P,(T,key,w);row.append(observed);checks+=1
  rows.append(row)
 rank=nmod_mat(rows[:ns],P).rank();aug=nmod_mat(rows,P).rank();pointrecords.append(dict(tau=T,source_rank=rank,augmented_rank=aug));print('ACTUAL_GF_POLYNOMIAL_MATRIX_ORIGINAL_QQ_POINT_CHECK',T,checks,rank,aug,flush=True)
assert checks==271362;result=dict(status='PASS_ALL_ACTUAL_FIXED_KAPPA5_GF_POLYNOMIAL_MATRIX_COLUMNS_INDEPENDENT_ORIGINAL_QQ_POINT_BINDINGS_AND_UNIT_SCALES',prime=P,specialization_kappa=5,source_keys=634,targets=3,rows=142,all_independent_cell_evaluations=checks,points=pointrecords,matrix_raw_sha256=A['raw_sha256'],native_export='work/7665_actual_fixed_kappa5_GF_matrix_export_native.json',seconds=time.monotonic()-start,scope='All actual GF matrix columns at3 exact original QQ points and recorded unit scales only; finite-field polynomial data for module-image exploration. No characteristic-zero target membership or AS exclusion.');Path('work/7666_actual_fixed_GF_matrix_independent_point_binding.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],checks,result['seconds'],flush=True)
