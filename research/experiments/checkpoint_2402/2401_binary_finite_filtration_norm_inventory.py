"""Exact norm-factor inventory for all 197 proven finite-filtration pivots."""
from pathlib import Path
src=Path('work/2393_binary_generic_cycle_filtration.py').read_text();exec(compile(src[:src.index('Q=NativeQuadraticFunctionField')],'work/2393_norm_inventory_setup','exec'))
import hashlib
path=Path('work/2393_binary_generic_cycle_filtration.json.gz');record=json.loads(gzip.decompress(path.read_bytes()));norms=record['recorded_nonzero_G8_norms'];unique={}
for i,co in enumerate(norms):unique.setdefault(json.dumps(co,sort_keys=True,separators=(',',':')),[]).append(i)
known={};known_json={};results=[]
def ep(poly):return[[int(m[0]),str(c)]for m,c in sorted(poly.to_dict().items())]
def key(poly):return hashlib.sha256(json.dumps(ep(poly),separators=(',',':')).encode()).hexdigest()
def symbol(poly):return sum(s.Rational(int(c.numerator),int(c.denominator))*t**int(m[0])for m,c in poly.to_dict().items())
def register(poly):
 poly=poly/poly.leading_coefficient();k=key(poly)
 if k not in known:known[k]=poly;known_json[k]={'polynomial':str(symbol(poly)),'coefficients':ep(poly),'degree':max(int(m[0])for m in poly.to_dict())}
 return k
for expr in [t,t-2,t+2,t-1,t+1,t*t-2,t*t-7,t*t-s.Rational(7,4),t**4-25*t*t+36,625*t**4-3074*t*t+7921,t**4-8*t*t+25,t**4-4*t*t+9]:
 for ff,e in s.factor_list(expr,t)[1]:register(B(ff).real)
def factor(q):
 assert q;q=q/q.leading_coefficient();out={}
 for k,ff in list(known.items()):
  while q.gcd(ff)==ff:q=q//ff;out[k]=out.get(k,0)+1
 if q!=B.polynomial_one:
  for ff,e in s.factor_list(symbol(q),t)[1]:
   poly=B(ff).real;poly=poly/poly.leading_coefficient();k=register(poly)
   for j in range(int(e)):assert q.gcd(poly)==poly;q=q//poly
   out[k]=out.get(k,0)+int(e)
 assert q==B.polynomial_one
 return out
def save():
 report={'status':'EXACT_PARTIAL_FACTOR_INVENTORY'if len(results)<len(unique)else'PASS_ALL197_PIVOT_NORM_FACTOR_INVENTORY','scope':'All197genericfiltrationpivotnormsandtheircomponentdenominators; not yet all originalMacaulay/candidate-cover exception factors or specialfiber classification.','proof_dependency_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'original_pivot_norm_count':len(norms),'unique_norm_count':len(unique),'completed_unique_norms':len(results),'factors':known_json,'results':results,'elapsed_seconds':time.monotonic()-begin};Path('work/2401_binary_finite_filtration_norm_inventory.json').write_text(json.dumps(report,indent=2)+'\n')
for n,(literal,indices)in enumerate(unique.items()):
 encoded=json.loads(literal);value=dec8(encoded);assert value
 nn=value.norm().norm().norm();assert nn
 numerator=nn.real*nn.real+nn.imag*nn.imag;denominator=nn.den**2;common=numerator.gcd(denominator);numerator=numerator//common;denominator=denominator//common
 nf=factor(numerator);dfac=factor(denominator);cf={}
 for c in comps(value):
  for k,e in factor(c.den).items():cf[k]=max(cf.get(k,0),e)
 results.append({'source_indices':indices,'base_norm_numerator':nf,'base_norm_denominator':dfac,'G8_component_denominator':cf});save();print('EXACT_PIVOT_NORM_FACTORED',n+1,'OF',len(unique),'ORIGINAL_INDICES',indices,'FACTOR_DEGREES',[(known_json[k]['degree'],e)for k,e in nf.items()],'SECONDS',time.monotonic()-begin,flush=True)
print('PASS ALL197_PIVOT_NORMS_FACTORED_EXACTLY',len(known),'KNOWN_FACTORS','SECONDS',time.monotonic()-begin,flush=True)
