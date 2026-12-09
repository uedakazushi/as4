"""Whole-row QQ division by actual Nc=k^2+k+1; no Nc inverse is used."""
from pathlib import Path
import json,time,struct,sys
from flint import fmpq
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
import importlib
m=importlib.import_module('8218_univariate_quotient_lift');start=time.monotonic();fresh=json.load(open('work/8330_current_quadratic_row_numerators.json'));word=17592186175744;by={r['source']:r for r in fresh['records']if r['word']==word};carrier=178;B=by[carrier];Nc=m.poly(B['N']);assert Nc==m.k*m.k+m.k+1;protected={210,178,1419,216,1376,1496};ops=[]
def sym(ts):return S.Poly.from_dict({(a,b):S.Rational(q)for a,b,q in ts},k,t,domain='QQ')
for key,A in sorted(by.items()):
 if key in protected:continue
 Q,R=divmod(m.poly(A['N']),Nc)
 if not Q or len(Q)>2048 or max(sum(v)for v in Q.to_dict())>80:continue
 Qs=sym(m.terms(Q));Rs=sym(m.terms(R));assert Qs*sym(B['N'])+Rs==sym(A['N'])
 assert Rs.degree(k)<2
 content,primitive=Qs.primitive();q=S.Rational(A['q'])/S.Rational(B['q'])*content;e=[a-b for a,b in zip(A['e'],B['e'])]
 assert S.Poly(primitive.as_expr()*q-Qs.as_expr()*S.Rational(A['q'])/S.Rational(B['q']),k,t,domain='QQ').is_zero
 ops.append(dict(destination=key,donor=carrier,word=word,actual_A=A,actual_B=B,quotient=m.terms(Q),remainder=m.terms(R),literal_q=str(q),literal_e=e,primitive_polynomial_coefficients=[[a,b,str(c)]for(a,b),c in primitive.as_dict().items()]))
raw=struct.pack('<III',0x41533445,28,21)+txt(fresh['input_raw_sha256'])+struct.pack('<I',len(ops))
for op in ops:
 P=sym(op['primitive_polynomial_coefficients']);raw+=struct.pack('<III',op['destination'],1,carrier)+item(0,P.as_expr(),S.Rational(op['literal_q']),op['literal_e'])
raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');path='work/8340_protected_quadratic_row_source_ops.bin.gz';sha=save(path,raw)
result=dict(status='PASS_ACTUAL_QQ_QUADRATIC_ROW_DIVISIONS_AND_INDEPENDENT_SYMPY_LITERAL_SCALARS_FULL_VECTOR_COST_PENDING',input_raw_sha256=fresh['input_raw_sha256'],fresh_actual_components='work/8330_current_quadratic_row_numerators.json',unit_construction_protected_source_keys=sorted(protected),file=path,ops_raw_sha256=sha,operations=ops,source_destination_operations=len(ops),source_AXPY_summands=len(ops),all_remainder_kappa_degrees_less_than_two=True,unknown_numerator_inverse_used=False,whole_vector_cost_or_membership_not_claimed=True,seconds=time.monotonic()-start)
Path('work/8340_quadratic_row_division_independent_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('ACTUAL_QUADRATIC_ROW_SOURCE_DIVISIONS_PASS',len(ops),time.monotonic()-start,flush=True)
