"""Exact source shears using polynomial quotients of a cheap actual carrier.

No inverse of the carrier numerator is introduced. Global savings remain a
separate full-vector preview obligation; a zero remainder in one row is local.
"""
from pathlib import Path
import json, sys, struct, time, sympy as S
from flint import fmpq_mpoly_ctx, fmpq
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
fresh_file, prefix = sys.argv[1:3]
carrier = int(sys.argv[3]) if len(sys.argv)>3 else 178
fresh=json.load(open(fresh_file)); ctx=fmpq_mpoly_ctx.get(('k','tau'))
records=fresh['records']; bases={r['word']:r for r in records if r['source']==carrier}
def poly(r): return ctx.from_dict({(a,b):fmpq(str(n))for a,b,n in r['N']})
def sym(r): return S.Poly.from_dict({(a,b):S.Rational(n)for a,b,n in r['N']},k,t,domain='QQ')
choices={}; start=time.monotonic()
for A in records:
 if A['source']==carrier or A['word'] not in bases: continue
 B=bases[A['word']]; Q,R=divmod(poly(A),poly(B))
 if not Q or len(Q)>128 or max((sum(m)for m in Q.to_dict()),default=0)>16:continue
 score=(len(R)-len(poly(A)),len(Q),A['word'])
 if score[0]>=0:continue
 if A['source'] not in choices or score<choices[A['source']][0]:choices[A['source']]=(score,A,B,Q,R)
raw=struct.pack('<III',0x41533445,28,21)+txt(fresh['input_raw_sha256'])+struct.pack('<I',len(choices))
ops=[]
for dest,(_,A,B,Q,R) in sorted(choices.items()):
 Qs=S.Poly.from_dict({m:S.Rational(str(c))for m,c in Q.to_dict().items()},k,t,domain='QQ')
 Rs=S.Poly.from_dict({m:S.Rational(str(c))for m,c in R.to_dict().items()},k,t,domain='QQ')
 assert Qs*sym(B)+Rs==sym(A)
 content,primitive=Qs.primitive(); q=S.Rational(A['q'])/S.Rational(B['q'])*content
 e=[a-b for a,b in zip(A['e'],B['e'])]
 assert S.cancel(q*primitive.as_expr()*S.prod(f**v for f,v in zip(SF,e))-S.Rational(A['q'])/S.Rational(B['q'])*Qs.as_expr()*S.prod(f**(a-b)for f,a,b in zip(SF,A['e'],B['e'])))==0
 raw+=struct.pack('<III',dest,1,carrier)+item(0,primitive.as_expr(),q,e)
 ops.append(dict(destination=dest,donor=carrier,word=A['word'],actual_A=A,actual_B=B,quotient=[[a,b,str(c)]for(a,b),c in Qs.as_dict().items()],remainder=[[a,b,str(c)]for(a,b),c in Rs.as_dict().items()],literal_q=str(q),literal_e=e))
raw+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
path=prefix+'_source_ops.bin.gz';sha=save(path,raw)
result=dict(status='PASS_EXACT_ACTUAL_ROW_POLYNOMIAL_DIVISION_AND_LITERAL_R_SCALARS_INDEPENDENT_SYMPY_FULL_VECTOR_SAVINGS_PENDING',input_raw_sha256=fresh['input_raw_sha256'],fresh_file=fresh_file,protected_source=carrier,file=path,ops_raw_sha256=sha,source_destination_operations=len(ops),source_AXPY_summands=len(ops),operations=ops,unknown_polynomial_inverse_used=False,whole_vector_proportionality_assumed=False,matrix_operation_applied=False,seconds=time.monotonic()-start)
Path(prefix+'_independent_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
print('EXACT_CARRIER_SOURCE_DIVISION_SCALARS_PASS',len(ops),flush=True)
