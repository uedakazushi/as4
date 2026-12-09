from pathlib import Path
import json,time
from flint import nmod_poly,fmpz_poly
st=time.monotonic();r=json.load(open('work/4788_exact_exception_resultant_factorization.json'));records=[]
for rec in r['factors']:
 degree=rec['degree']
 if degree<=1:continue
 co=list(map(int,rec['coefficients']));possible=set(range(degree+1));proof=[]
 for p in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091,1093,1097,1103,1109,1117,1123]:
  f=nmod_poly([a%p for a in co],p)
  if f.degree()!=degree or f.gcd(f.derivative()).degree()!=0:continue
  c,factors=f.factor();degrees=[int(g.degree()) for g,e in factors for j in range(int(e))];sums={0}
  for d in degrees:sums|={a+d for a in list(sums)}
  possible&=sums;proof.append({'prime':p,'irreducible_reduction_factor_degrees':degrees,'remaining_possible_rational_factor_degrees':sorted(possible)});print('RATIONAL_IRREDUCIBILITY_DEGREE_INTERSECTION',degree,p,sorted(possible),time.monotonic()-st,flush=True)
  if possible=={0,degree}:break
 assert possible=={0,degree},('INSUFFICIENT_MODULAR_PATTERNS',degree,possible)
 records.append({'degree':degree,'status':'PASS_IRREDUCIBLE_OVER_QQ_BY_INCOMPATIBLE_MODULAR_FACTOR_DEGREES','coefficient_list_sha256':__import__('hashlib').sha256(json.dumps(rec['coefficients']).encode()).hexdigest(),'modular_degree_certificates':proof})
report={'status':'PASS_EXACT_DEGREE60_AND495_FACTORS_IRREDUCIBLE_OVER_QQ','records':records,'proof':'At every prime the full degree is preserved and the polynomial is squarefree. Any proper QQ factor would reduce to a product of irreducible modp factors, so its degree must belong to every subset-sum set. Their intersection contains only0 and the full degree.','seconds':time.monotonic()-st};Path('work/4794_resultant_factor_irreducibility_certificates.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
