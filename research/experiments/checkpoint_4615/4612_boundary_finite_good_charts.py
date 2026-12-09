from pathlib import Path
import sys,json,time
import sympy as S
from flint import fmpq,nmod_poly
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from diagonal_boundary_matrix import modular_boundary_minor
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());cover=json.load(open('work/4608_boundary_two_basis_cover.json'));critical={('-1','1'),('1','1'),('-3','1')};records=[];unresolved=[];nn=S.Symbol('n');linears=[[0]*8]+[[int(i==j)for i in range(8)]for j in range(8)]+[[1,2,3,5,7,11,13,17],[2,3,5,7,11,13,17,19],[1]*8,[3,1,4,1,5,9,2,6]]
for index,factor in enumerate(cover['common_factors']):
 key=tuple(factor['coefficients']);poly=S.Poly.from_list([S.Rational(c)for c in reversed(key)],nn);assert poly.is_irreducible
 if key in critical:records.append({'factor_coefficients':list(key),'status':'EXCLUDED_THREE_KNOWN_MODEL_STRATA'});continue
 prime=1000000007;root_primes=0;attempts=[];found=False
 for search in range(128):
  cs=[]
  for c in key:
   c=fmpq(c);assert int(c.denominator)%prime;cs.append(int(c.numerator)*pow(int(c.denominator),-1,prime)%prime)
  g=nmod_poly(cs,prime);assert g.degree()==poly.degree();roots=g.roots()
  if roots:
   at=int(roots[0][0]);assert g(at)==0;root_primes+=1
   for linear in linears:
    r=modular_boundary_minor(source,linear,prime,at);attempts.append({'prime':prime,'root':at,'linear':linear,'rank_GF':r['rank_GF']})
    if r['rank_GF']==330 and r['minor_determinant']:
     records.append({'factor_coefficients':list(key),'irreducible_over_QQ':True,'prime':prime,'root':at,'linear':linear,'minor':r,'status':'POSITIVE_FULL_MONOMIAL_330_MINOR_FOR_ALL_CHARZERO_CONJUGATES'});found=True;break
   if found or root_primes>=3:break
  prime=int(S.nextprime(prime+1))
 if not found:unresolved.append({'factor_coefficients':list(key),'attempts':attempts});print('UNRESOLVED_BOUNDARY_FACTOR',index,poly.degree(),attempts,flush=True)
 report={'status':'FINITE_GOOD_CHART_DATA_ONLY_FLAT_CLOSURE_PROOF_STILL_REQUIRED','records':records,'unresolved':unresolved,'seconds':time.monotonic()-st};Path('work/4612_boundary_finite_good_charts.json').write_text(json.dumps(report,indent=2)+'\n');print('BOUNDARY_FACTOR',index,'degree',poly.degree(),'found_good_chart',found,'linear',records[-1].get('linear')if found else None,'seconds',time.monotonic()-st,flush=True)
print('ALL_BOUNDARY_FACTORS_PROCESSED',len(records),'unresolved',len(unresolved),time.monotonic()-st,flush=True)
