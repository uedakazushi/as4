"""Rabin certificates modulo a prime imply irreducibility over QQ.
This is separate from any target membership or AS assertion.
"""
from pathlib import Path
import json,math,time
from flint import nmod_poly
from sympy import primerange,factorint
started=time.monotonic();inp=json.load(open('work/6645_old_L_H_bad_factorization.json'));records=[]
for item in inp['factors']:
 coeffs=list(map(int,item['coefficients']));degree=item['degree'];assert len(coeffs)==degree+1 and math.gcd(*coeffs)==1
 found=None
 for prime in primerange(2,10001):
  if coeffs[-1]%prime==0:continue
  q=nmod_poly([c%prime for c in coeffs],prime)*pow(coeffs[-1],-1,prime)
  _,factors=q.factor()
  if len(factors)==1 and factors[0][0].degree()==degree and factors[0][1]==1:found=(prime,q);break
 assert found is not None,('NO_MODULAR_IRREDUCIBILITY_PRIME_IN_BOUNDED_SEARCH',degree)
 prime,q=found;x=nmod_poly([0,1],prime);h=x;checkdegrees={degree//int(p)for p in factorint(degree)};checks=[]
 for j in range(1,degree+1):
  h=h.pow_mod(prime,q)
  if j in checkdegrees:
   g,s,t=q.xgcd(h-x);assert g==nmod_poly([1],prime) and s*q+t*(h-x)==g
   checks.append({'Frobenius_iteration':j,'remainder_coefficients':list(map(int,h)),'Bezout_q_coefficients':list(map(int,s)),'Bezout_remainder_minus_x_coefficients':list(map(int,t))})
 assert h==x
 r={'degree':degree,'primitive_original_coefficients':coeffs,'prime':int(prime),'monic_mod_prime_coefficients':list(map(int,q)),'prime_divisors_of_degree':list(map(int,factorint(degree))),'proper_Frobenius_Bezout_checks':checks,'final_Frobenius_iteration':degree,'final_remainder_equals_x':True,'irreducible_over_QQ_by_primitive_reduction':True};records.append(r);print('PASS_RABIN_IRREDUCIBILITY_MOD_PRIME_IMPLIES_QQ',degree,prime,time.monotonic()-started,flush=True)
Path('work/6665_old_H_L_bad_factor_modular_irreducibility.json').write_text(json.dumps({'status':'PASS_EXPLICIT_MODULAR_RABIN_CERTIFICATES_FOR_BOTH_OLD_H_L_BAD_FACTORS','records':records,'seconds':time.monotonic()-started,'scope':'Only irreducibility. Actual generic NN identities and fixed minor nonzero modulo each factor image remain separate.'},indent=2)+'\n')
