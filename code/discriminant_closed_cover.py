"""Exact division support and reciprocal cover by a nonzero modular resultant."""
import math
from flint import fmpq,fmpq_poly,fmpz_poly,nmod_poly

def key(p):return tuple(map(str,(p/p.leading_coefficient()).coeffs()))
def parameter_polynomial(p):
 cs={}
 for m,c in p.to_dict().items():
  assert not any(m[1:]);cs[int(m[0])]=c
 return fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs,default=0)+1)])
def check_support(p,allowed):
 assert p
 if p.degree()<=0:return
 co,fs=p.factor();reconstructed=fmpq_poly([co])
 for f,e in fs:
  reconstructed=reconstructed*f**e;assert key(f)in allowed,('DIVISION_FACTOR_OUTSIDE_COVER',str(f))
 assert reconstructed==p

def primitive_integers(cs):
 a=list(map(fmpq,cs));den=math.lcm(*(int(c.denominator)for c in a));integers=[int(c*den)for c in a];g=math.gcd(*integers);integers=[c//g for c in integers]
 return integers if integers[-1]>0 else[-c for c in integers]
def balanced_product(polys,one):
 if not polys:return one
 while len(polys)>1:polys=[polys[j]*polys[j+1]if j+1<len(polys)else polys[j]for j in range(0,len(polys),2)]
 return polys[0]
def verify_reciprocal_cover(factors,certificate):
 allowed={tuple(r['coefficients'])for r in factors};assert len(allowed)==len(factors)==2829
 for r in factors:
  p=fmpq_poly(list(map(fmpq,r['coefficients'])));assert p and p.degree()==r['degree']and key(p)==tuple(r['coefficients'])
 Ekeys={tuple(r['coefficients'])for r in certificate['remaining_factors']};assert len(Ekeys)==32 and Ekeys<=allowed
 E=balanced_product([fmpz_poly(primitive_integers(k))for k in Ekeys],fmpz_poly([1]));Er=fmpz_poly(list(reversed(E.coeffs())));assert Er==E or Er==-E;assert list(map(str,E.coeffs()))==certificate['E_primitive_integer_coefficients']and E.degree()==50
 prime=certificate['prime'];assert prime==2305843009213693951;other=[primitive_integers(k)for k in allowed if k not in Ekeys];degree=sum(len(p)-1 for p in other);valuation=sum(next(j for j,c in enumerate(p)if c)for p in other)
 for p in other:assert p[-1]%prime and next(c for c in p if c)%prime
 C=balanced_product([nmod_poly(p,prime)for p in other],nmod_poly([1],prime));Cr=nmod_poly(list(reversed(C.coeffs())),prime);assert C.degree()==degree==31743 and Cr.degree()==degree-valuation==31742;resultant=int(C.resultant(Cr));assert resultant and str(resultant)==certificate['nonzero_modular_resultant']
 assert sum(r['degree']for r in factors)==31793
 return {'status':'PASS_EXACT_RECIPROCAL_CLOSED_COVER','D_degree':31793,'E_degree':50,'E_keys':Ekeys,'E_polynomial':fmpq_poly(list(map(fmpq,E.coeffs()))),'nonzero_modular_resultant':str(resultant),'prime':prime}
