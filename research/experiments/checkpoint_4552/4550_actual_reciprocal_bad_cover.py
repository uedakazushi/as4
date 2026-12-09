from pathlib import Path
import sys,json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from discriminant_curve_small_model import small_model_sources
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('qq',));o=fmpq_poly([1]);factors={};count=0

def poly(s):
 p=fmpq_mpoly(s,pc);cs={int(m[0]):c for m,c in p.to_dict().items()};return fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs,default=0)+1)])
def key(p):p=p/p.leading_coefficient();return tuple(map(str,p.coeffs()))
def include(p,source):
 global count
 assert p;count+=1
 if p.degree()<=0:return
 co,fs=p.factor()
 reconstructed=fmpq_poly([co])
 for pf,e in fs:reconstructed=reconstructed*pf**e
 assert reconstructed==p
 for f,e in fs:
  k=key(f);factors.setdefault(k,{'polynomial':f/f.leading_coefficient(),'sources':set()})['sources'].add(source)
for degree in range(2,8):
 log=Path('work/4540_d'+str(degree)+'_replay_bad_polynomials.txt')
 for line in log.read_text().splitlines():include(poly(line),'d'+str(degree)+'_actual_native_division_or_pivot')
 data=json.loads(gzip.decompress(Path('work/4526_commutative_vectors/d'+str(degree)+'_coordinates.json.gz').read_bytes()))
 unique={tuple(row['d'])for row in data['coordinates']}
 for cs in unique:include(fmpq_poly(list(map(fmpq,cs))),'d'+str(degree)+'_coordinate_denominator')
 print('LOGGED_FACTORS',degree,'calls',count,'unique',len(factors),time.monotonic()-st,flush=True)
small=json.load(open('work/4531_small_model_literal.json'))
for r in small['identities']:include(poly(r['common_denominator']),'small_model_literal_identity_denominator')
raw=json.load(open('work/4508_discriminant_mu3_sources.json'));ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));ds={'context':ctx,'Q':[fmpq_mpoly(s,ctx)for s in raw['Q']],'P':fmpq_mpoly(raw['P'],ctx),'Pf':[fmpq_mpoly(s,ctx)for s in raw['Pf']]};sd=small_model_sources(ds,small['conics']);dst=sd['context'];q,s,f,z=dst.gens();mons=[]
import itertools
for ix in itertools.combinations_with_replacement(range(3),3):
 m=dst.constant(1)
 for j in ix:m=m*[s,f,z][j]
 mons.append(m)
for ix in small['source_basis_keys']:
 if ix<150:prior=ds['Q'][ix//10].compose(q,*sd['W'])*mons[ix%10]
 else:j,k=divmod(ix-150,3);prior=ds['Pf'][j].compose(q,*sd['W'])*[s,f,z][k]
 h,rem=divmod(prior,sd['sources'][ix]);assert not rem and h and all(not any(m[1:])for m in h.to_dict());include(poly(str(h)),'small_model_source_normalization')
h,rem=divmod(ds['P'].compose(q,*sd['W']),sd['P']);assert not rem;include(poly(str(h)),'small_model_P_normalization')
for p,mon in zip(sd['conics'],[(2,0,0),(0,2,0)]):
 cs={int(m[0]):c for m,c in p.to_dict().items()if m[1:]==mon};include(fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)]),'small_model_no_infinity_leading_coefficient')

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
report={'status':'PASS_EXACT_FACTOR_SUPPORT_AND_RECIPROCAL_BAD_COVER_BY_NONZERO_MODULAR_RESULTANT','all_logged_support_factors_reconstructed':True,'factor_count':len(factors),'D_degree':sum(len(k)-1 for k in factors),'complement_degree':degree,'E_degree':Ei.degree(),'E_primitive_integer_coefficients':list(map(str,Ei.coeffs())),'E_self_reciprocal_up_to_sign':True,'prime':prime,'complement_and_reverse_degrees_preserved_mod_prime':True,'nonzero_modular_resultant':str(resultant),'remaining_factors':previous['reflected_cover_remaining_factors'],'AS_claim_asserted':False,'seconds':time.monotonic()-st};Path('work/4550_reciprocal_bad_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
