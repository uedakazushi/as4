"""Clear one row before unit Gauss, using a protected QQ quotient basis.

All scalar weights lie in the original S21 ring. This does not assert savings:
only full-vector NN and canonical byte previews may accept source operations.
"""
from pathlib import Path
import json,struct,time,importlib,sympy as S,collections
from flint import fmpq,fmpq_poly
m=importlib.import_module('8218_univariate_quotient_lift')
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
fresh=json.load(open('work/8228_all_sources_linear_row_numerators.json'));by={r['source']:r for r in fresh['records']};mass={a['source']:a['NN']for a in fresh['source_mass']}
carrier=1464;Nc=m.poly(by[carrier]['N']);assert Nc==3*m.t-4;t0=fmpq(4,3)
F={j:m.restrict(m.poly(r['N']),t0)for j,r in by.items()};basis={};protected={193,carrier,404,1409,1382,1441};start=time.monotonic()
def reduce(p,w,sign):
 while p and p.degree()in basis:
  B,W=basis[p.degree()];q=p[p.degree()];p-=q*B
  for j,v in W.items():
   w[j]=w.get(j,fmpq(0))+sign*q*v
   if not w[j]:del w[j]
 return p,w
order=sorted(F,key=lambda j:(0 if j in protected else 1,mass[j],F[j].degree(),j))
for j in order:
 if not F[j]:continue
 p,w=reduce(F[j],{j:fmpq(1)},-1)
 if p:
  q=p[p.degree()];basis[p.degree()]=(p/q,{j:v/q for j,v in w.items()});protected.add(j)
choices=[];distribution=collections.Counter()
for j in by:
 if j in protected:continue
 rem,w=reduce(F[j],{},+1);assert not rem;distribution[len(w)]+=1
 if len(w)>25:continue
 diff=m.poly(by[j]['N'])-sum((q*m.poly(by[b]['N'])for b,q in w.items()),m.zero)
 Q,R=divmod(diff,Nc);assert not R
 if Q:w[carrier]=Q
 if not w:continue
 if len(Q)>2048 or max((a+b for a,b in Q.monoms()),default=0)>80:continue
 choices.append((len(w),-mass[j],j,w,Q))
choices.sort(key=lambda x:x[:3]);choices=choices[:110]
raw=struct.pack('<III',0x41533445,28,21)+txt(fresh['input_raw_sha256'])+struct.pack('<I',len(choices));ops=[];checks=0
def poly(ts):return S.Poly.from_dict({(a,b):S.Rational(c)for a,b,c in ts},k,t,domain='QQ')
for _,_,j,w,Q in choices:
 A=by[j];weights={b:(v if hasattr(v,'to_dict')else m.ctx.constant(v))for b,v in w.items()};assert not(set(weights)-protected)
 independent=sum((poly(m.terms(v))*poly(by[b]['N'])for b,v in weights.items()),S.Poly(0,k,t,domain='QQ'));assert independent==poly(A['N'])
 raw+=struct.pack('<II',j,len(weights));terms=[]
 for b,v in weights.items():
  B=by[b];weight=poly(m.terms(v));content,primitive=weight.primitive();q=S.Rational(A['q'])/S.Rational(B['q'])*content;e=[a-b for a,b in zip(A['e'],B['e'])]
  assert S.Poly(q*primitive.as_expr()-S.Rational(A['q'])/S.Rational(B['q'])*weight.as_expr(),k,t,domain='QQ').is_zero
  raw+=struct.pack('<I',b)+item(0,primitive.as_expr(),q,e);checks+=1
  terms.append(dict(source=b,polynomial_weight=m.terms(v),q=str(q),e=e))
 ops.append(dict(destination=j,actual_destination_source_key=j,donors=terms,predicted_selected_row_zero=True))
raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');path='work/8238_quotient_row_source_ops.bin.gz';sha=save(path,raw)
result=dict(status='PASS_EXACT_PROTECTED_QUOTIENT_ROW_RELATIONS_AND_LITERAL_R_SCALARS_INDEPENDENT_SYMPY_FULL_VECTOR_SAVINGS_PENDING',input_raw_sha256=fresh['input_raw_sha256'],file=path,ops_raw_sha256=sha,actual_source_records_file='work/8228_all_sources_linear_row_numerators.json',protected_sources=sorted(protected),quotient_basis_rank=len(basis),full_quotient_relation_support_distribution=dict(distribution),source_destination_operations=len(ops),source_AXPY_summands=checks,operations=ops,unit_identity_donors_all_protected=True,all_actual_selected_source_rows_become_zero_if_applied=True,unknown_polynomial_inverse_used=False,actual_module_operation_applied=False,seconds=time.monotonic()-start)
Path('work/8238_quotient_row_independent_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('PROTECTED_QUOTIENT_ROW_SOURCE_RELATIONS_PASS',len(basis),len(ops),checks,dict(distribution),result['seconds'],flush=True)
