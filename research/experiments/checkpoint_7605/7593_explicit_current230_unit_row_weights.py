from pathlib import Path
from fractions import Fraction
from math import lcm,gcd
from flint import fmpz_mpoly,fmpq_mat,fmpq
import json,time
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();D=json.load(open('work/7554_exact_lazy230_saved_source_pool.json'));row=next(r for r in D['pools']if r['row']==302055424);bykey={e['source_key']:e for e in row['entries']};L=fmpz_mpoly('8*tau-173',ctx);v=S.Rational(173,8);unique={};polys={}
for e in row['entries']:
 F=fmpz_mpoly(e['N'],ctx);polys[e['source_key']]=F;A=S.Poly.from_dict({tuple(map(int,m)):int(c)for m,c in F.to_dict().items()},(k,t),domain='QQ');R=S.Poly(A.as_expr().subs(t,v),k,domain='QQ')
 if R:
  token=tuple(R.monic().all_coeffs())
  if token not in unique:unique[token]=(e,R)
gens=list(unique.values());attempts=[];winner=None
for degree in range(16):
 if time.monotonic()-start>60:break
 nv=len(gens)*(degree+1);nr=max(int(R.degree())for e,R in gens)+degree+1;A=fmpq_mat(nr,nv+1);A[0,nv]=1
 for j,(e,R)in enumerate(gens):
  for(a,),c in R.as_dict().items():
   for b in range(degree+1):A[a+b,j*(degree+1)+b]=fmpq(str(c))
 Q,rank=A.rref();pivots=[];good=True
 for i in range(nr):
  pivot=next((j for j in range(nv)if Q[i,j]),None)
  if pivot is None:
   if Q[i,nv]:good=False
  else:pivots.append((i,pivot))
 attempts.append(dict(multiplier_degree=degree,unknowns=nv,rows=nr,rank=rank,unit_in_span=good));print('EXACT_LINEAR_QUOTIENT_MACAULAY',degree,nr,nv,good,flush=True)
 if not good:continue
 x=[Fraction(0)]*nv
 for i,j in pivots:x[j]=Fraction(str(Q[i,nv]))
 terms=[]
 for j,(e,R)in enumerate(gens):
  values=x[j*(degree+1):(j+1)*(degree+1)];den=lcm(*(c.denominator for c in values));F=ctx.from_dict({(b,0):int(c*den)for b,c in enumerate(values)if c})
  if F:terms.append((e['source_key'],Fraction(1,den),F))
 den=lcm(*(q.denominator for key,q,F in terms));total=ctx.constant(den)
 for key,q,F in terms:total-=F*polys[key]*int(q*den)
 quotient,rem=divmod(total,L);assert not rem
 if quotient:terms.append((260,Fraction(1,den),quotient))
 def primitive(q,F):
  content=gcd(*(int(c)for c in F.to_dict().values()));content=abs(content);return q*content,ctx.from_dict({m:int(c)//content for m,c in F.to_dict().items()})
 weights=[];Nsum=ctx.constant(0);all_den=lcm(*(q.denominator for key,q,F in terms))
 for key,q,F in terms:
  Nsum+=F*polys[key]*int(q*all_den);q,F=primitive(q,F);e=bykey[key];weights.append(dict(source_key=key,q=str(q/Fraction(e['q'])),unknown_numerator=str(F),known_factor_powers=[-n for n in e['known_factor_powers']],raw_polynomial_weight_q=str(q),raw_polynomial_weight_N=str(F),source_unknown_numerator=e['N']))
 assert Nsum==ctx.constant(all_den)
 expr=S.Integer(0)
 for w in weights:expr+=S.Rational(w['raw_polynomial_weight_q'])*S.sympify(w['raw_polynomial_weight_N'].replace('^','**'),locals={'k':k,'tau':t})*S.sympify(w['source_unknown_numerator'].replace('^','**'),locals={'k':k,'tau':t})
 assert S.Poly(expr-1,k,t,domain='QQ').is_zero
 w=weights[0];assert not S.Poly(expr-1+S.Rational(w['raw_polynomial_weight_q'])*S.sympify(w['raw_polynomial_weight_N'].replace('^','**'),locals={'k':k,'tau':t}),k,t,domain='QQ').is_zero
 winner=dict(row=row['row'],target_known_unit='1',quotient_multiplier_degree=degree,weights=weights,all_original_saved_actual_source_row_ZZ_identity=True,independent_Sympy_QQ_identity=True,actual_numerator_plusone_rejected=True,maximum_weight_polynomial_degree=max(int(fmpz_mpoly(w['unknown_numerator'],ctx).total_degree())for w in weights),maximum_weight_rational_digits=max(len(w['q'])for w in weights),full_actual_vector_membership_and_covector_transport_pending=True);break
report=dict(status='CURRENT230_UNIT_ROW_EXPLICIT_SAVED_SOURCE_COMBINATION_DISCOVERY_ONLY'if winner else'BOUNDED_LINEAR_ROW_UNIT_WITNESS_NOT_FOUND',winner=winner,attempts=attempts,seconds=time.monotonic()-start,scope='Exact current230 row-coordinate unit combination only. Requires full actual source vectors, exact two-block coefficient updates and full virtual vector certificate before use. No Gaussian reduction or classification claim.');Path('work/7593_explicit_current230_unit_row_weights.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],None if not winner else (len(winner['weights']),winner['maximum_weight_polynomial_degree'],winner['maximum_weight_rational_digits']),report['seconds'],flush=True)
