from pathlib import Path
import json,time
import sympy as S
from flint import fmpq,nmod_poly
st=time.monotonic();co=list(map(fmpq,json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_literals.json'))['localization_D_coefficients']));out=[]
for p in [1009,1033,1049]:
 for r in map(int,S.sqrt_mod(2,p,all_roots=True)):
  cv=lambda c:int(c.numerator)*pow(int(c.denominator),-1,p)%p;D=nmod_poly([cv(c)for c in co],p);m=(1273+900*r)*pow(23,-1,p)%p;J=nmod_poly([cv(c)*pow(m,j,p)%p for j,c in enumerate(co)],p);g=D.gcd(J);C=(835-592*r)*pow(2116,-1,p)%p;k=(40*r-57)*pow(7,-1,p)%p;b=(3819-2700*r)*pow(2116,-1,p)%p;a=(1273-900*r)*pow(2116,-1,p)%p;E=nmod_poly([0,1],p)
  for t in [C,C*k%p,b,a,-a%p]:E*=nmod_poly([-t%p,0,1],p)
  print('MODULAR_GCD_PROPOSAL',p,r,'degree',g.degree(),'E11divides',not(g%E),'expected_exact',g*pow(int(g[g.degree()]),-1,p)==E,flush=True);out.append({'prime':p,'r_embedding':r,'gcd_degree':g.degree(),'E11_divides':not bool(g%E),'gcd_monic_coefficients':[int(g[j])for j in range(g.degree()+1)]})
Path('work/4970_other_s_two_chart_modular_gcd_verified.json').write_text(json.dumps({'status':'MODULAR_PROPOSALS_ONLY_EXACT_QQsqrt2_DIVISION_AND_POSITIVE_RESULTANT_STILL_NEEDED','records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
