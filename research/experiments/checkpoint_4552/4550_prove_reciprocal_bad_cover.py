from pathlib import Path
s=Path('work/4542_logged_allclosed_cover_inventory.py').read_text().split('reciprocal=[]')[0]
s=s.replace('co,fs=p.factor()','co,fs=p.factor()\n reconstructed=fmpq_poly([co])\n for pf,e in fs:reconstructed=reconstructed*pf**e\n assert reconstructed==p')
s+='''
from flint import fmpz_poly,nmod_poly
import math
previous=json.load(open('work/4542_logged_allclosed_cover_inventory.json'));expected={tuple(r['coefficients'])for r in previous['all_distinct_factors']};assert expected==set(factors)
Ekeys={tuple(r['coefficients'])for r in previous['reflected_cover_remaining_factors']}
def integral(cs):
 a=list(map(fmpq,cs));den=math.lcm(*(int(c.denominator)for c in a));ints=[int(c*den)for c in a];g=math.gcd(*ints);ints=[c//g for c in ints]
 if ints[-1]<0:ints=[-c for c in ints]
 return ints
def balanced(polys,one):
 if not polys:return one
 while len(polys)>1:polys=[polys[j]*polys[j+1]if j+1<len(polys)else polys[j]for j in range(0,len(polys),2)]
 return polys[0]
Ei=balanced([fmpz_poly(integral(k))for k in Ekeys],fmpz_poly([1]));Er=fmpz_poly(list(reversed(Ei.coeffs())));assert Er==Ei or Er==-Ei
prime=2305843009213693951
import sympy as S
assert S.isprime(prime)
other=[integral(k)for k in factors if k not in Ekeys];degree=sum(len(cs)-1 for cs in other);valuation=sum(next(j for j,c in enumerate(cs)if c)for cs in other)
for cs in other:assert cs[-1]%prime and next(c for c in cs if c)%prime
print('BALANCED_MODULAR_COMPLEMENT_PRODUCT',len(other),degree,'prime',prime,'sec',time.monotonic()-st,flush=True)
C=balanced([nmod_poly(cs,prime)for cs in other],nmod_poly([1],prime));assert C.degree()==degree;Cr=nmod_poly(list(reversed(C.coeffs())),prime);assert Cr.degree()==degree-valuation
print('MODULAR_NONZERO_RESULTANT_READY',C.degree(),Cr.degree(),time.monotonic()-st,flush=True);resultant=int(C.resultant(Cr));assert resultant
report={'status':'PASS_EXACT_FACTOR_SUPPORT_AND_RECIPROCAL_BAD_COVER_BY_NONZERO_MODULAR_RESULTANT','all_logged_support_factors_reconstructed':True,'factor_count':len(factors),'D_degree':sum(len(k)-1 for k in factors),'complement_degree':degree,'E_degree':Ei.degree(),'E_primitive_integer_coefficients':list(map(str,Ei.coeffs())),'E_self_reciprocal_up_to_sign':True,'prime':prime,'complement_and_reverse_degrees_preserved_mod_prime':True,'nonzero_modular_resultant':str(resultant),'remaining_factors':previous['reflected_cover_remaining_factors'],'AS_claim_asserted':False,'seconds':time.monotonic()-st};Path('work/4550_reciprocal_bad_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],time.monotonic()-st,flush=True)
'''
Path('work/4550_actual_reciprocal_bad_cover.py').write_text(s)
