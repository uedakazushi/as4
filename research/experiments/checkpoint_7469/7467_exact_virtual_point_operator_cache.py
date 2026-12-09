from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,gzip,hashlib,time,struct
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);Bfile='work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz';B=decode(Bfile)[4000000000];lambdaPath='work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz';L=decode(lambdaPath);pre=json.load(open('work/7461_actual_exact_multiplier_prepass_report.json'));assert pre['status'].startswith('PASS_')and pre['all_multiplier_ZZ_identities']==637;assert hashlib.file_digest(gzip.open(lambdaPath,'rb'),'sha256').hexdigest()==pre['multipliers_raw_sha256'];words=list(map(int,Path('work/7445_current261_word_rows.txt').read_text().split()))[1:];assert len(words)==261 and words==sorted(words);pivot=8858374144;retained=[w for w in words if w!=pivot];assert len(retained)==260
chain=['work/7388_full_actual_seven_unit_projection_inverse_binding.json','work/7409_full_actual_one_degree3_unit_projection_inverse_binding.json','work/7423_full_actual_seven_cubic_projection_inverse_binding.json','work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'];parentRAW=json.load(open('work/7348_actual_exact_closed_matrix_binding.json'))['current_primary_raw_sha256']
for p in chain:
 c=json.load(open(p));assert c['status'].startswith('PASS_')and c['parent_raw_sha256']==parentRAW and c['all_retained_coefficients_unscaled'];parentRAW=c['child_raw_sha256']
assert parentRAW==pre['parent_raw_sha256'];pointpaths=[json.load(open('work/7348_actual_exact_closed_matrix_binding.json'))['cache']]
for p in ['work/7373_five_exact_point_bindings.json','work/7391_four_more_exact_point_bindings.json','work/7399_extra_two_point_bindings.json','work/7414_three_more_exact_point_bindings.json']:
 d=json.load(open(p));assert d['status'].startswith('PASS_');pointpaths.extend(x['cache']for x in d['points'])
assert len(pointpaths)==15;helper=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(helper[helper.index('def decodepoint('):helper.index('\ndef encode(')]);cases=[];B_checks=0;lambda_checks=0;weights=json.load(open('work/7444_actual_delta_squared_source_combination.json'))['winner']['weights'];W={x['source_key']:(Fraction(x['q']),x['known_factor_powers'],pol(x['unknown_numerator']))for x in weights};fieldreport=None
for path in pointpaths:
 K,T,ns,nt,values,pointwords=decodepoint(path);assert(ns,nt)==(634,3)and set(words)<=set(pointwords)and set(values)==set(L);sfvalues=[int(F(K,T))for F in sf];assert all(sfvalues)
 def evaluate(v):
  if v is None:return Fraction(0)
  q,e,N=v;r=q*int(N(K,T))
  for f,a in zip(sfvalues,e):r*=Fraction(f)**a
  return r
 bvalues={w:evaluate(B.get(w))for w in words};pvalue=Fraction(sfvalues[4]**2);assert bvalues[pivot]==pvalue;alphas={key:evaluate(v)for key,v in W.items()};lvalues={}
 for w in words:assert bvalues[w]==sum((a*values[key].get(w,Fraction(0))for key,a in alphas.items()),Fraction(0));B_checks+=1
 for key,col in values.items():
  assert len(L[key])<=1 and(not L[key]or pivot in L[key]);q=evaluate(L[key].get(pivot));assert q==col.get(pivot,Fraction(0))/pvalue;lvalues[key]=q;lambda_checks+=1
 cases.append(dict(kappa=K,tau=T,base_point_cache=path,base_point_compressed_sha256=hashlib.file_digest(open(path,'rb'),'sha256').hexdigest(),known_unit_pivot_value=str(pvalue),virtual_source_values={str(w):str(q)for w,q in bvalues.items()if q},multipliers={str(key):str(q)for key,q in lvalues.items()if q}))
 if(K,T)==(5,7):
  P=1000000007;keys=list(values)
  def mod(q):assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
  A=nmod_mat([[mod(values[key].get(w,Fraction(0)))for key in keys]for w in words],P);old_source=nmod_mat([[int(A[i,j])for j in range(ns)]for i in range(len(words))],P).rank();old_aug=A.rank();F=nmod_mat([[(mod(values[key].get(w,Fraction(0)))-mod(lvalues[key])*mod(bvalues[w]))%P for key in keys]for w in retained],P);new_source=nmod_mat([[int(F[i,j])for j in range(ns)]for i in range(len(retained))],P).rank();new_aug=F.rank();assert new_source==old_source-1 and new_aug==old_aug-1
  finite=dict(prime=P,kappa=K,tau=T,source_keys=keys[:ns],target_keys=keys[ns:],word_rows=retained,row_values=[[int(F[i,j])for j in range(ns+nt)]for i in range(len(retained))]);Path('work/7467_virtual_point57_finite_matrix.json').write_text(json.dumps(finite,indent=2)+'\n');fieldreport=dict(old_source_rank=old_source,old_augmented_rank=old_aug,new_source_rank=new_source,new_augmented_rank=new_aug,source_nonzero_columns=sum(any(int(F[i,j])for i in range(len(retained)))for j in range(ns)),target_point_supports=[sum(bool(F[i,j])for i in range(len(retained)))for j in range(ns,ns+nt)])
 print('EXACT_POINT_OPERATOR',K,T,'B261_and_lambda637_checked',flush=True)
r=dict(status='PASS_EXACT_FIFTEEN_POINT_VIRTUAL_SOURCE_AND_MULTIPLIER_OPERATOR_CACHE_FULL_STREAM_CERTIFICATE_PENDING',physical_base_raw_sha256=parentRAW,physical_base_rows=261,virtual_ambient_words=retained,virtual_source_all_point_independent_source_combination_QQ_checks=B_checks,all_actual_multiplier_point_QQ_checks=lambda_checks,cases=cases,finite_point57_diagnostic=fieldreport,source_frame_chain=chain,input_lambda_raw_sha256=pre['multipliers_raw_sha256'],seconds=time.monotonic()-start,scope='Exact operator point values on ancestral full QQ caches with unchanged retained entries. New full GF matrices can be generated without materializing giant child. Finite rank is diagnostic only; no global row identity, AS claim or adopted virtual matrix. Full actual streamed forward/inverse still pending.');Path('work/7467_exact_virtual_point_operator_cache.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS_EXACT_VIRTUAL_POINT_OPERATOR_CACHE',B_checks,lambda_checks,fieldreport,r['seconds'],flush=True)
