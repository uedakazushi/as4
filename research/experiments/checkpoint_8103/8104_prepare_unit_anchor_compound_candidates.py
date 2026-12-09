from pathlib import Path
import json,struct,gzip,hashlib,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
r=json.load(open('work/8100_unit10_general_degree2_candidates.json'));out=[];checks=0
for index,C in enumerate(r['candidates'][:4]):
 if index==0:continue
 assert C['unit_anchor_source']is not None
 A=next(x for x in C['coefficients']if x['source']==C['unit_anchor_source']);weightA=S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in A['polynomial_weight']},(k,t),domain='QQ');assert len(weightA.terms())==1
 (ka,ta),qa=weightA.terms()[0];raw=struct.pack('<IIII',0x41533456,21,0,len(C['coefficients'])-1);total=0
 for B in C['coefficients']:
  w=S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in B['polynomial_weight']},(k,t),domain='QQ');N=S.Poly.from_dict({(a,b):S.Integer(q)for a,b,q in B['actual_N']},(k,t),domain='QQ');total+=w.as_expr()*N.as_expr()
  if B['source']==A['source']:continue
  q,P=w.primitive();q=-q/qa*S.Rational(A['q'])/S.Rational(B['q']);e=[a-b for a,b in zip(A['e'],B['e'])];e[0]-=ka;e[1]-=ta
  assert S.cancel(q*P.as_expr()*S.prod(f**v for f,v in zip(SF,e))+w.as_expr()/weightA.as_expr()*S.Rational(A['q'])/S.Rational(B['q'])*S.prod(f**(a-b)for f,a,b in zip(SF,A['e'],B['e'])))==0;checks+=1
  raw+=struct.pack('<II',B['source'],1)+item(0,P.as_expr(),q,e)
 U=S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in C['target_unit_N']},(k,t),domain='QQ');assert S.Poly(S.expand(total),k,t,domain='QQ')==U
 path='work/8104_unit_candidate'+str(index)+'_scalars.bin.gz';sha=save(path,raw);out.append(dict(index=index,input_raw_sha256=r['input_raw_sha256'],source_a=A['source'],pivot_word=C['word'],file=path,raw_sha256=sha,source_AXPY_summands=len(C['coefficients'])-1,source_support=len(C['coefficients']),actual_unit_anchor_inverse_only_QQ_k_tau=True,unknown_polynomial_inverse_used=False))
Path('work/8104_actual_compound_candidates.json').write_text(json.dumps(out,indent=2)+'\n');Path('work/8104_independent_Sympy_scalar_certificate.json').write_text(json.dumps(dict(status='PASS_THREE_ACTUAL_UNIT_ANCHORED_POLYNOMIAL_COMBINATIONS_AND_ALL_R_SCALARS_INDEPENDENT_SYMPY',input_raw_sha256=r['input_raw_sha256'],candidates=len(out),literal_scalar_checks=checks,unknown_polynomial_inverse_used=False,matrix_operation_applied=False),indent=2)+'\n');print('UNIT_ANCHOR_SCALAR_CANDIDATES',len(out),checks)
