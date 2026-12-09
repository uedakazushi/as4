from pathlib import Path
from fractions import Fraction
from flint import nmod_poly,nmod_mat,fmpz_mpoly_ctx,fmpz_mpoly
import json,time
start=time.monotonic();ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');D=json.load(open('work/7606_four_prime_degree6_QQ_candidates.json'));H=json.load(open('work/7611_conditional_small_coefficient208_minor.json'));drop=H['drop_word_rows'];P=1000000007;degree_bound=6*22;mat=[]
for c in D['candidates']:
 cells={w['word']:w for w in c['weights']};mat.append([(Fraction(cells[w]['q']),fmpz_mpoly(cells[w]['N'],ctx).to_dict())if w in cells else(Fraction(0),{})for w in drop])
sftexts=json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors'];sfs=[fmpz_mpoly(s,ctx)for s in sftexts]

def qm(q):assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P

def univariate(q,F,fixed_coordinate,fixed_value):
 co=[0]*7
 for ex,v in F.items():
  a,b=map(int,ex);fixed_exp=a if fixed_coordinate=='k'else b;free_exp=b if fixed_coordinate=='k'else a
  while len(co)<=free_exp:co.append(0)
  co[free_exp]=(co[free_exp]+int(v)*pow(fixed_value,fixed_exp,P))%P
 return nmod_poly([v*qm(q)%P for v in co],P)

def interpolate_consecutive(values):
 diff=list(values);poly=nmod_poly([],P);fall=nmod_poly([1],P);inv_factorial=1
 for j in range(len(values)):
  poly+=fall*(diff[0]*inv_factorial%P)
  diff=[(diff[i+1]-diff[i])%P for i in range(len(diff)-1)]
  fall*=nmod_poly([-j,1],P);inv_factorial=inv_factorial*pow(j+1,-1,P)%P
 return poly
records=[]
for fixed_coordinate,fixed_value in [('k',5),('k',7),('tau',7),('tau',11)]:
 A=[[univariate(q,F,fixed_coordinate,fixed_value)for q,F in row]for row in mat]
 def determinant(x):return int(nmod_mat([[int(F(x))for F in row]for row in A],P).det())
 values=[determinant(i)for i in range(degree_bound+1)];poly=interpolate_consecutive(values);assert all(int(poly(i))==y for i,y in enumerate(values));assert all(int(poly(i))==determinant(i)for i in [137,149,163]);remainder=poly;factors=[]
 for i,F in enumerate(sfs):
  f=univariate(Fraction(1),F.to_dict(),fixed_coordinate,fixed_value)
  if f.degree()<=0:continue
  exponent=0
  while remainder:
   quotient,rem=divmod(remainder,f)
   if rem:break
   remainder=quotient;exponent+=1
  if exponent:factors.append(dict(known_factor_index=i,exponent=exponent))
 unit,fac=remainder.factor();R=dict(fixed_coordinate=fixed_coordinate,fixed_value=fixed_value,determinant_univariate_degree=poly.degree(),known_SF_divisibility=factors,remaining_degree=remainder.degree(),remaining_monic_factors=[dict(coefficients=[int(f[i])for i in range(f.degree()+1)],degree=f.degree(),multiplicity=int(e))for f,e in fac],extra_point_determinant_checks=3);records.append(R);print('DELETED22_BLOCK_GF_UNIVARIATE',fixed_coordinate,fixed_value,poly.degree(),'remaining',remainder.degree(),flush=True)
report=dict(status='DELETED22_POLYNOMIAL_BLOCK_EXACT_FINITE_FIELD_UNIVARIATE_FACTOR_DIAGNOSTIC_ONLY',prime=P,determinant_total_degree_upper_bound=degree_bound,records=records,seconds=time.monotonic()-start,scope='Exact finite-field determinant interpolation under the polynomial degree bound, with3 extra determinant evaluations. Finite-field factors are not lifted QQ factors or AS exceptional values. No new known unit or classification exclusion is asserted.');Path('work/7631_deleted22_block_modular_univariate_factor_diagnostic.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
