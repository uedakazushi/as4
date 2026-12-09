from pathlib import Path
from fractions import Fraction
import json,hashlib,sympy as S
k,t=S.symbols('k tau');SF=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];assert len(SF)==15;fixed=[S.expand(F.subs(k,5))for F in SF];assert all(F!=0 for F in fixed);records=[]
def read_relations(path,nf):
 tokens=iter(Path(path).read_text().split());n=int(next(tokens));out=[]
 for i in range(n):
  count=int(next(tokens));drop=int(next(tokens));terms={}
  for j in range(count-1 if nf==13 else count):
   word=int(next(tokens));q=Fraction(next(tokens));N=S.sympify(next(tokens).replace('^','**'),locals={'k':k,'tau':t});e=[int(next(tokens))for _ in range(nf)];assert word not in terms;terms[word]=(q,N,e+[0]*(15-nf))
  if nf==13:terms[drop]=(Fraction(-1),S.Integer(1),[0]*15)
  assert drop in terms,(path,i,drop,list(terms)[:8],len(terms));out.append((drop,terms))
 try:next(tokens);raise AssertionError('trailing literal tokens')
 except StopIteration:pass
 return out
for path,nf in [('work/6962_current302_literal_row_relations.txt',13),('work/7223_six_triangular_independent_literal_relations.txt',15),('work/7417_nonunit_residual_literal_relation.txt',15)]:
 rows=read_relations(path,nf)
 for i,(drop,terms)in enumerate(rows):
  q,N,e=terms[drop];N5=S.Poly(S.expand(N.subs(k,5)),t,domain='ZZ');assert N5 and q;value=S.Rational(q.numerator,q.denominator)*N5.as_expr()*S.prod(F**n for F,n in zip(fixed,e));assert S.cancel(value)!=0;records.append(dict(path=path,index=i,drop_word=drop,original_numerator=str(N),specialized_numerator=str(N5.as_expr()),q=str(q),known_SF_powers=e,nonzero_in_R5=True))
assert len(records)==9
r=dict(status='PASS_NINE_RECORDED_ROW_DELETION_COEFFICIENTS_SPECIALIZE_NONZERO_AT_KAPPA5',specialization_kappa=5,known15_factors_all_nonzero_polynomials_or_QQ_constants=True,records=records,literal_file_sha256={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in sorted({a['path']for a in records})},proof='Each selected nonunit row coefficient is q*N*product(S15_i^e_i). At kappa5 every S15_i is a nonzero rational constant or known nonzero linear polynomial. The specialized N and q are nonzero, so the deletion coefficient is nonzero in the coefficient domain R5. Exact global row identities therefore retain same-witness positive transport over R5. Source column update identities with coefficients in the S15 ring also specialize, including updates obtained by an exact division; a nonunit source-pivot inverse is not assumed.',scope='Only these nine recorded row-deletion pivots and known15 factor specializations are audited here. Complete provenance from the original AS/Pfaffian source presentation, all operator chain metadata and target definitions must still be bound before a new AS exclusion.');Path('work/7718_fixed_kappa5_nonunit_row_pivot_specialization_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],[(a['drop_word'],a['specialized_numerator'])for a in records],flush=True)
