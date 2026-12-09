from pathlib import Path
src=Path('work/2313_tone_quadratic_point_annihilators.py').read_text();ns={};exec(src[:src.index('allpoints=[]')],ns);globals().update(ns)
from apolar_native_quadratic_filtration import certify

def base_decode(coeff):
 value=K.zero
 for c in coeff:value=value*tk+K.convert(s.Rational(c))
 return value
def decode(co):return F(base_decode(co['a']))+F(base_decode(co['b']))*F.generator
witness=json.load(open('work/2314_tone_quadratic_field_filtration_search.json'));assert witness['found'];assert base_decode(witness['field_D'])==D
spacesF={int(j):[[decode(co)for co in row]for row in rows]for j,rows in witness['subspaces'].items()};pointsF=[[decode(co)for co in row]for row in witness['points']];table={int(j):tuple(edge)for j,edge in witness['filtration'].items()}
minimal=sum(s.Rational(int(c.numerator),int(c.denominator))*theta**(len(K.mod.to_list())-1-j)for j,c in enumerate(K.mod.to_list()))
def modbase(co,prime,root):
 result=0
 for cq in co.to_list():result=(result*root+int(cq.numerator)*pow(int(cq.denominator)%prime,-1,prime))%prime
 return result
chosen=None;prime=1000000007
for attempt in range(80):
 prime=int(s.nextprime(prime));roots=s.Poly(minimal,theta,modulus=prime).ground_roots()
 for root in sorted(int(x)%prime for x in roots):
  try:dd=modbase(D,prime,root)
  except ValueError:continue
  if dd and pow(dd,(prime-1)//2,prime)==1:
   sqrtD=int(s.sqrt_mod(dd,prime));chosen=(prime,root,sqrtD);break
 if chosen:break
assert chosen;prime,root,sqrtD=chosen;print('QUADRATIC_NATIVE_PIVOT_EMBEDDING',chosen,flush=True)
def sample(co):return(modbase(co.a,prime,root)+sqrtD*modbase(co.b,prime,root))%prime
def unit(co):assert co
result=certify(wd,F,sample,prime,spacesF,pointsF,table,witness['full'],unit_callback=unit);norms=result.pop('pivot_norms');result['verified_nonzero_base_field_norm_count']=len(norms);result['pivot_embedding']=chosen
# Identify the ideals combinatorially as spans of the six point lines.
space_subsets={}
for n in range(5):
 for subset in itertools.combinations(range(len(pointsF)),n):
  SS=rbF([pointsF[j]for j in subset],4);kk=tuple(tuple((co.a,co.b)for co in row)for row in SS)
  for ident,space in spacesF.items():
   target=tuple(tuple((co.a,co.b)for co in row)for row in space)
   if kk==target and ident not in space_subsets:space_subsets[ident]=list(subset)
assert set(space_subsets)==set(spacesF);result['ideal_point_subsets']=space_subsets
Path('work/2316_tone_independent_quadratic_filtration.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS INDEPENDENT_ELEVEN_IDEAL_QUADRATIC_FIELD_KOSZUL_FILTRATION',len(norms),flush=True)
for name,co in [('rho',rho),('ell0',ell0),('ell1',ell1),('A',A),('B',B),('C',C),('D',D)]:print('SIMPLIFIED_FIELD_COEFFICIENT',name,s.simplify(K.to_sympy(co)),flush=True)
