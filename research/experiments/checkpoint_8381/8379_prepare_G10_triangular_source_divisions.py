"""Reduce the last fill covector modulo a quadratic/cubic triangular ideal.
No inverse of either unknown carrier is used in R. Full-vector preview pending.
"""
from pathlib import Path
exec(Path('work/8313_quadratic_carrier_number_field_units.py').read_text().split('candidates=[]')[0])
import sys,struct,gzip,hashlib
from fractions import Fraction
fresh=json.load(open('work/8376_G10_fill_covector.json'));by={r['source']:r for r in fresh['records']if r['source']<6000};Nc=m.poly(by[178]['N']);assert Nc==m.k*m.k+m.k+1
F=fieldpoly(by[1419]['N']);assert F.degree()==3
ops=[];rawsha=fresh['output_raw_sha256'];prefix='work/8379_G10_triangular'
def dictionary(ts):return {(a,b):Fraction(c)for a,b,c in ts if Fraction(c)}
def times(a,b):
 d={}
 for (i,j),c in a.items():
  for (h,l),v in b.items():d[i+h,j+l]=d.get((i+h,j+l),Fraction(0))+c*v
 return {e:v for e,v in d.items()if v}
def plus(a,b):
 d=dict(a)
 for e,v in b.items():d[e]=d.get(e,Fraction(0))+v
 return {e:v for e,v in d.items()if v}
for key,A in sorted(by.items()):
 if key in [178,1419]:continue
 N=m.poly(A['N']);q,r=fieldpoly(A['N']).div(F);w=lift(q);rem=lift(r);v,res=divmod(N-w*m.poly(by[1419]['N'])-rem,Nc);assert not res
 if not w and not v:continue
 weights={b:x for b,x in [(178,v),(1419,w)]if x}
 assert N==rem+sum((x*m.poly(by[b]['N'])for b,x in weights.items()),m.zero)
 # Independent rational coefficient convolution, without FLINT/SymPy products.
 full=dictionary(m.terms(rem))
 for b,x in weights.items():full=plus(full,times(dictionary(m.terms(x)),dictionary(by[b]['N'])))
 assert full==dictionary(A['N'])
 donors=[]
 for b,x in weights.items():
  Q=S.Poly.from_dict({(a,c):S.Rational(str(v))for(a,c),v in x.to_dict().items()},(k,t),domain='QQ');content,P=Q.primitive();B=by[b];scale=S.Rational(A['q'])/S.Rational(B['q'])*content;e=[a-c for a,c in zip(A['e'],B['e'])]
  assert S.Poly(scale*P.as_expr(),k,t,domain='QQ')==S.Rational(A['q'])/S.Rational(B['q'])*Q
  donors.append(dict(source=b,polynomial_coefficient=m.terms(x),literal_q=str(scale),literal_e=e,literal_N=[[a,c,str(v)]for(a,c),v in P.as_dict().items()]))
 ops.append(dict(destination=key,donors=donors,original_N=A['N'],remainder_N=m.terms(rem),original_N_terms=len(N),remainder_N_terms=len(rem)))
def text(s):
 b=str(s).encode();return struct.pack('<I',len(b))+b
def item(d):
 out=struct.pack('<Q',0)+text(d['literal_q'])+struct.pack('<21q',*d['literal_e'])+struct.pack('<I',len(d['literal_N']))
 for a,b,n in d['literal_N']:out+=struct.pack('<I',a|(b<<8))+text(n)
 return out
raw=struct.pack('<III',0x41533445,28,21)+text(rawsha)+struct.pack('<I',len(ops))
for op in ops:
 raw+=struct.pack('<II',op['destination'],len(op['donors']))
 for d in op['donors']:raw+=struct.pack('<I',d['source'])+item(d)
raw+=struct.pack('<I',2**32-1)+text('protected_source_donors_only');path=prefix+'_source_ops.bin.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0))
result=dict(status='PASS_TRIANGULAR_QQ_DIVISIONS_INDEPENDENT_FRACTION_CONVOLUTION_LITERAL_SCALARS_FULL_COLUMN_COST_PENDING',input_raw_sha256=rawsha,literal_last_Gauss_trace_raw_sha256=fresh['literal_trace_raw_sha256'],fill_covector_not_an_actual_remaining_row=True,protected_sources=[178,1419],operations=ops,source_destination_operations=len(ops),source_AXPY_summands=sum(len(x['donors'])for x in ops),file=path,ops_raw_sha256=hashlib.sha256(raw).hexdigest(),coefficient_field_quotient_only='QQ[zeta]/(zeta^2+zeta+1)',unknown_polynomial_inverse_used=False,matrix_operation_applied=False,seconds=time.monotonic()-start)
Path(prefix+'_independent_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print('TRIANGULAR_COVECTOR_DIVISIONS_PASS',len(ops),result['source_AXPY_summands'],result['seconds'],flush=True)
