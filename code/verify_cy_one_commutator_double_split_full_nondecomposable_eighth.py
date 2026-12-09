"""Every nondecomposable both-external four-cross candidate at gamma=1/8 is symmetric.

Two fully audited localized Groebner calculations cover all ratios except1/3;
the latter is computed over QQ separately. This is candidate classification,
not a proof of AS regularity for the resulting two-parameter family203.
"""
from pathlib import Path
import json,time
import sympy as s
from sympy.polys.rings import ring,PolyElement
from sympy.polys import groebnertools
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q
rho=s.symbols('rho')

def inputs():
 k=s.Rational(1,64);S=ss;T=rho*S;m=S-T;L=(1-rho)/(k*(1+rho))
 n={x[5]:L*(x[7]-k*x[6])+x[8]/k+m}
 n[x[1]]=L*(n[x[5]]-k*x[2]-S)+x[6]/k+m/k
 n[x[3]]=L*(x[4]-k*n[x[5]]-k*T)+x[7]/k+m
 n[x[0]]=L*(n[x[3]]-k*n[x[1]])+n[x[5]]/k
 vals={tt:T,hh:k,kk:k,g:s.Rational(1,8)}
 raw=sorted({s.factor(v.subs(vals,simultaneous=True).subs(n,simultaneous=True)) for v in Q},key=str)
 variables=[x[i] for i in [2,4,6,7,8]]+[ss];polys=[];removed=[]
 for f in raw:
  if not f:continue
  pp=s.Poly(f,*variables);power=min(mon[-1] for mon in pp.monoms());new=s.cancel(f/ss**power)
  for coefficient in s.Poly(new,*variables).coeffs():
   for factor,n0 in s.factor_list(s.denom(coefficient),rho)[1]:assert s.Poly(factor,rho).monic().as_expr()==rho+1
  assert s.cancel(new*ss**power-f)==0
  polys.append(new);removed.append(power)
 return polys,removed

def audited_basis(expressions,variables):
 PR,*gens=ring(variables,s.QQ.frac_field(rho),'grevlex');polys=[PR.from_expr(v) for v in expressions]
 leading=set();oldmonic=PolyElement.monic;oldrem=PolyElement.rem
 def monic(f):
  if f.ring==PR and f:leading.add(f.LC)
  return oldmonic(f)
 def rem(f,divisors):
  divisors=list(divisors)
  if f.ring==PR:
   for d in divisors:
    if d:leading.add(d.LC)
  return oldrem(f,divisors)
 try:
  PolyElement.monic=monic;PolyElement.rem=rem
  GB=groebnertools.groebner(polys,PR,method='buchberger')
 finally:PolyElement.monic=oldmonic;PolyElement.rem=oldrem
 # Audit the consequence's own reduction as well as all input reductions.
 assert all(not f.rem(GB) for f in polys)
 dividend=PR.from_expr(ss**2);remainder=dividend.rem(GB);assert not remainder
 for f in GB:
  if f:leading.add(f.LC)
 factors=set()
 for co in leading:
  for part in s.fraction(PR.domain.to_sympy(co)):
   for f,n in s.factor_list(part,rho)[1]:factors.add(s.Poly(f,rho).monic().as_expr())
 return factors,{'variables':list(map(str,variables)),'order':'grevlex','basis':[str(f.as_expr()) for f in GB],
 'all_divided_leading_coefficients':sorted(str(PR.domain.to_sympy(v)) for v in leading),'unit_factors':list(map(str,sorted(factors,key=str))),'consequence':'s^2 belongs to the localized ideal'}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();expressions,removed=inputs()
 first=[x[i] for i in [2,4,6,7,8]]+[ss];second=[ss]+[x[i] for i in [8,7,6,4,2]]
 a,report1=audited_basis(expressions,first);b,report2=audited_basis(expressions,second)
 common=a&b;assert common=={rho,rho-1,rho+1,rho-s.Rational(1,3)}
 special=s.groebner([f.subs(rho,s.Rational(1,3)) for f in expressions],*first,domain=s.QQ,order='grevlex')
 assert special.reduce(ss**2)[1]==0
 report={'status':'PASS','scope':'All nondecomposable both-external four-cross candidates at gamma=1/8.',
 'prior_reduction':'202 gives h=k=1/64 whenever p=s+t and m=s-t are both nonzero. P ensures p!=0.',
 'asymmetric_domain':'s!=0, rho=t/s not in {0,1,-1}. All divided powers of s are units.',
 'input_polynomials':list(map(str,expressions)),'removed_powers_of_s':removed,'first_localized_basis':report1,'second_localized_basis':report2,
 'common_exception_factors':list(map(str,sorted(common,key=str))),'remaining_ratio_one_third_basis':list(map(str,special)),
 'uniform_contradiction':'Each point rho!=0,+/-1 lies in at least one audited localization, except rho=1/3; the latter is computed directly. Every case gives s^2=0 contrary to s!=0.',
 'complete_candidate_conclusion':'After the actual P and PQ transformations, every nondecomposable gamma=1/8 candidate is exactly the two-parameter normal form203 with r!=0,1 and W arbitrary.',
 'classification_count':'Unchanged:21 completed regular families and5 isolated classes. Regularity of the two-parameter candidate family203 is still open.',
 'elapsed_seconds':time.monotonic()-start,'limitations':['AS regularity of family203, the nondecomposable gamma!=1/8 stratum, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_nondecomposable_eighth_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all nondecomposable eighth-volume candidates reduce to the complete symmetric two-parameter atlas203; AS regularity remains unproved',flush=True)
if __name__=='__main__':main()
