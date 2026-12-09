from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,gzip,hashlib,struct,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);D=json.load(open('work/7467_exact_virtual_point_operator_cache.json'));M=json.load(open('work/7492_exact_lazy259_block_projection_manifest.json'));Bfile='work/7487_exact_second_virtual_source.bin.gz';Lfile='work/7497_actual_second_triangular_multipliers_multipliers.bin.gz';B=decode(Bfile)[4000000000];L=decode(Lfile);pre=json.load(open('work/7497_actual_second_triangular_multipliers_report.json'));assert hashlib.file_digest(gzip.open(Bfile,'rb'),'sha256').hexdigest()==pre['virtual_source_raw_sha256']and hashlib.file_digest(gzip.open(Lfile,'rb'),'sha256').hexdigest()==pre['multipliers_raw_sha256'];r1,r2=M['projection']['delete_rows'];words=[w for w in D['virtual_ambient_words']if w!=r2];assert len(words)==259;weights=json.load(open('work/7483_virtual260_tau_square_tau_minusfour_unit_search.json'))['winner']['weights'];W={a['source_key']:(Fraction(a['q']),a['known_factor_powers'],pol(a['unknown_numerator']))for a in weights};P=1000000007
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);raw=bytearray(struct.pack('<5I',0x4153344b,1,P,len(D['cases']),len(words)));raw.extend(struct.pack('<'+'Q'*len(words),*words));reports=[];bc=lc=0
for case in D['cases']:
 path=case['base_point_cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==case['base_point_compressed_sha256'];K,T,ns,nt,C,oldwords=decodepoint(path);sv=[int(F(K,T))for F in sf];assert all(x%P for x in sv)
 def evaluate(v):
  if v is None:return Fraction(0)
  q,e,F=v;z=q*int(F(K,T))
  for f,power in zip(sv,e):z*=Fraction(f)**power
  return z
 def mod(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
 b1={int(w):Fraction(q)for w,q in case['virtual_source_values'].items()};l1={int(key):Fraction(q)for key,q in case['multipliers'].items()};b2={w:evaluate(B.get(w))for w in D['virtual_ambient_words']};assert b2[r2]==sv[1]**2*sv[3];alpha={key:evaluate(a)for key,a in W.items()};l2={}
 for w in D['virtual_ambient_words']:
  assert b2[w]==sum((a*(C[key].get(w,0)-l1.get(key,0)*b1.get(w,0))for key,a in alpha.items()),Fraction(0));bc+=1
 for key in C:
  v=evaluate(L[key].get(r2));assert v==(C[key].get(r2,0)-l1.get(key,0)*b1.get(r2,0))/b2[r2];l2[key]=v;lc+=1
 keys=list(C);rows=[[(mod(C[key].get(w,0))-mod(l1.get(key,0))*mod(b1.get(w,0))-mod(l2[key])*mod(b2[w]))%P for w in words]for key in keys];A=nmod_mat(rows,P);R,rank=A.rref();source_rank=nmod_mat(rows[:ns],P).rank();assert rank>=source_rank
 if(K,T)==(5,7):assert(rank,source_rank)==(142,142)
 raw.extend(struct.pack('<3I',K,T,rank))
 for i in range(rank):raw.extend(struct.pack('<'+'I'*len(words),*(int(R[i,j])for j in range(len(words)))))
 reports.append(dict(kappa=K,tau=T,source_rank=source_rank,augmented_rank=rank,base_point_cache=path,base_point_compressed_sha256=case['base_point_compressed_sha256']));print('EXACT_LAZY259_POINT_ROWSPACE',K,T,rank,flush=True)
file='work/7505_exact_lazy259_point_rowspace_basis.bin.gz';Path(file).write_bytes(gzip.compress(raw,compresslevel=6,mtime=0));report=dict(status='PASS_EXACT_LAZY259_FIFTEEN_POINT_SOURCE_COMBINATION_AND_ALL_MULTIPLIER_QQ_CHECKS_ADMISSIBLE_FINITE_ROWSPACE_BASES',prime=P,word_rows=words,points=reports,all_second_source_point_QQ_checks=bc,all_second_multiplier_point_QQ_checks=lc,all_QQ_point_denominators_admissible=True,known_unit_factors_all_admissible=True,raw_sha256=hashlib.sha256(raw).hexdigest(),compressed_sha256=hashlib.file_digest(open(file,'rb'),'sha256').hexdigest(),rowspace_file=file,exact_lazy_expression_sha256=M['expression_sha256'],input_operator_RAW_sha256=dict(B2=pre['virtual_source_raw_sha256'],lambda2=pre['multipliers_raw_sha256']),seconds=time.monotonic()-start,scope='Exact finite-field rowspace bases of full634source+3target QQ point matrices under the proved block operator. Only necessary constraints on global row relations; finite ranks do not prove global membership or AS exclusion.');Path('work/7505_exact_lazy259_fifteen_point_rowspace_binding.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],bc,lc,report['seconds'],flush=True)
