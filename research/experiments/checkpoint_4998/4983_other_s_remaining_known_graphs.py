from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly
st=time.monotonic();l=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_other_s_uniform_Koszul_literals.json'));D=fmpq_poly(list(map(fmpq,l['localization_D_coefficients'])));aa=[];bb=[];ma,mb=fmpq(1),fmpq(0)
for c in D.coeffs():aa.append(c*ma);bb.append(c*mb);ma,mb=(1273*ma+1800*mb)/23,(900*ma+1273*mb)/23
A,B=fmpq_poly(aa),fmpq_poly(bb);K=fmpq_poly(list(map(fmpq,json.load(open('work/4977_other_s_E77_exception_factorization_verified.json'))['known_degree21_coefficients'])));report=[];z=fmpq_poly([0,1])
for g,e in K.factor()[1]:
 assert e==1;g=g/g.leading_coefficient();gg,iv,_=B.xgcd(g);row={'factor':list(map(str,g.coeffs())),'degree':g.degree(),'B_gcd_degree':gg.degree(),'A_gcd_degree':A.gcd(g).degree()}
 if gg.degree()==0:
  phi=(-A*iv)%g;assert (phi*phi-2)%g==0;row['r_phi_coefficients']=list(map(str,phi.coeffs()));row['opposite_reflected_D_unit']=A.gcd(g).degree()==0; exclusions={}
  for sign in [1,-1]:
   r=sign*phi;C=(835-592*r)/2116;k=(40*r-57)/7;b=(3819-2700*r)/2116;a=(1273-900*r)/2116
   exclusions[str(sign)]=[name for name,v in [('u_infty',z*z-C),('u_zero',z*z-C*k),('Pzero_u_delta',z*z-b),('nonAS_u_delta2',z*z-a),('Pzero_u_minusdelta',z*z+a)]if not v%g]
  row['geometric_exclusions_by_r_graph']=exclusions
 else:row['both_reflected_D_zero']=not A%g and not B%g
 report.append(row);print(row,flush=True)
Path('work/4983_other_s_remaining_known_graphs_verified.json').write_text(json.dumps({'known_factors':report,'seconds':time.monotonic()-st},indent=2)+'\n')
