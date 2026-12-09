from pathlib import Path
import json,sys,time
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
from discriminant_closed_fiber_minors import verify_point_profile
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());cover=json.load(open('work/4592_diagonal_two_basis_cover.json'));fixed=json.load(open('work/4593_exact_fixed_diagonal_quotients.json'));assert [r['dimensions']for r in fixed]==[[1,9,32,65,40],[1,9,32,65,58],[1,9,30,50,45]];n=S.Symbol('n');records=[];exceptions=[]
for factor in cover['common_factors']:
 cs=[fmpq(c)for c in factor['coefficients']];g=fmpq_poly(cs);sp=S.Poly.from_list([S.Rational(str(c))for c in reversed(cs)],n);assert sp.is_irreducible
 if tuple(factor['coefficients'])in {('-1','1'),('1','1'),('-3','1')}:
  records.append({'factor_coefficients':factor['coefficients'],'status':'EXACT_QQ_SPECIAL_STRATUM_ALREADY_LITERAL_CERTIFIED'});continue
 prime=1000000007;attempts=[];found=False
 for attempt in range(12):
  coeff=[]
  for c in cs:assert int(c.denominator)%prime;coeff.append(int(c.numerator)*pow(int(c.denominator),-1,prime)%prime)
  gg=nmod_poly(coeff,prime);assert gg.degree()==g.degree();roots=gg.roots()
  if roots:
   a=int(roots[0][0]);assert gg(a)==0;profile=verify_point_profile(source['Q'],source['Pf'],9,a,prime,4);attempts.append({'prime':prime,'root':a,'dimensions':profile['dimensions']})
   if profile['dimensions']==[1,9,30,47,24]:
    records.append({'factor_coefficients':factor['coefficients'],'irreducible_over_QQ':True,'prime':prime,'root':a,'profile':profile,'status':'POSITIVE_NESTED_MINOR_PROPOSAL_FOR_FORMAL_LOCAL_CRAMER_LIFT'});found=True;break
   if len(attempts)>=3:break
  prime=int(S.nextprime(prime+1))
 if not found:exceptions.append({'factor_coefficients':factor['coefficients'],'attempts':attempts});print('UNRESOLVED_CLOSED_FACTOR',factor['coefficients'],attempts,flush=True)
 report={'status':'FINITE_CLOSED_POSITIVE_MINOR_DATA_PROOF_LEMMA_STILL_REQUIRED','records':records,'unresolved':exceptions,'seconds':time.monotonic()-st};Path('work/4595_diagonal_finite_closed_profiles.json').write_text(json.dumps(report,indent=2)+'\n');print('FINITE_FACTOR_PROFILE',factor['coefficients'],'matched',found,time.monotonic()-st,flush=True)
print('COMPLETE_FINITE_DATA',len(records),'unresolved',len(exceptions),time.monotonic()-st,flush=True)
