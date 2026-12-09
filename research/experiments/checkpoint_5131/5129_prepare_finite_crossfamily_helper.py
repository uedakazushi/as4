from pathlib import Path
s=Path('work/5127_third_node_crossfamily_tensor_identifications.py').read_text();body=s[s.index('r=K.generator;'):s.index("Path('work/5127_third_node_crossfamily_tensor_identifications.json')")];body=body.replace("Path('.')","root").replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())")
pre='''"""Exact node gluing and separation data for the three finite resonant AS families."""
from pathlib import Path
import json,time,functools,itertools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree27_open import compact_recovery
from first_I_resonant_third_degree40_open import qqpoly,complete_norm
from first_I_resonant_third_degree2_Koszul import decode
from first_I_tzero_resonant_quartic import build_candidate,original_tensors

def verify_finite_crossfamily_gluing(root,degree40,other_literals):
 st=time.monotonic();src=construct_third_model(root)
 B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']];C,P=compact_recovery(src)
'''
post='''
 u=K(B(S.Symbol('u')));b=delta**3;kappa=(40*r-57)/7;L=1+alpha
 assert full_norm(b*(b-1)*(b-kappa)*(b-delta)*(b+delta)*(b-delta**2))
 assert full_norm(kappa*(kappa-1)*(kappa-delta)*(kappa+delta)*(kappa-delta**2))
 # Only xy=17 can make the three marked roots collide. It is globally excluded.
 xy=9+alpha*L*(u+b/u)
 assert xy-17==alpha*L*(u-delta)*(u-delta**2)/u
 # Third homogeneous S coordinate: off B14 zeros only on B4; proper B14 S is a unit.
 ss=F(u*u)*C[0][5];sn,sd=complete_norm(ss);U=qqpoly('u');B4=qqpoly('u^4-120*u^3+270*u^2-120*u+1')
 B14=next(qqpoly(q)for q in degree40['degree40_factors']if qqpoly(q).degree()==14)
 expected=U**32*B4**4;assert sn/sn.leading_coefficient()==expected/expected.leading_coefficient()
 assert sd/sd.leading_coefficient()==B14**4/B14.leading_coefficient()**4
 nn,dd=complete_norm(ss/W[1]);assert nn.gcd(B14).degree()==0 and dd.gcd(B14).degree()==0
 assert B4.gcd((U-1)*qqpoly('u^2-198*u+1')).degree()==0
 # Fixed family: the exact homogeneous fourth coordinate is 4h^3.
 zs=S.Symbol('z');BZ=GaussianMultivariateFunctionField(zs);KZ=IteratedQuadraticAlgebra(BZ,2);z=KZ(BZ(zs));rz=KZ.generator
 fixed=build_candidate(root,KZ,z,rz);D=(64+44*rz)*z**6+4*z**3+20*rz-28
 assert D*fixed['V'][4]==4*z**3
 # The already source-certified primitive second-family coordinates give a global S divisor.
 cc=(835-592*rz)/2116;kap=(40*rz-57)/7;aa=(1273-900*rz)/2116;dz=3-2*rz
 U4=decode(other_literals['primitive_compact_coordinates'][4],KZ)
 assert U4==(z*z-aa)*(z*z-cc)**2*(z*z-cc*kap)
 assert (aa-cc*kap)/(aa-cc)==dz**2
 assert full_norm(cc*kap*aa*(kap-1)*(aa-cc)*(aa-cc*kap))
 # z=infinity has degree8 leading coefficient one; z=0 has nonzero value.
 assert full_norm(aa*cc**3*kap)
 print('PASS_GLOBAL_HOMOGENEOUS_S_DIVISORS_AND_MARKED_ROOT_SEPARATION_DATA',time.monotonic()-st,flush=True)
 return {'status':'PASS_THREE_FINITE_RESONANT_FAMILY_EXACT_GLUING_AND_SEPARATION_AUDIT',
  'fresh_original_third_source':True,'node_projection_x_y_7_7':True,
  'all256_third_X25_minus70r_equals_fixed_fzero_u_delta_cubed':True,
  'all256_third_X25_plus70r_equals_other_s_u_delta_cubed':True,
  'fixed_and_other_s_homogeneous_S_nonzero_on_all_finite_AS':True,
  'third_S_zero_support_B4_and_proper_B14_S_unit':True,
  'three_marked_roots_distinct_off_xy17':True,'all_gluing_parameter_points_distinct_and_allowed':True,
  'new_exact_crossfamily_pairs':[['Eprime(25,-70r)','F(delta^3)'],['Eprime(25,70r)','O(delta^3)']],
  'parent_fixed_other_s_pairs':[['F(1)','O(1)'],['F(kappa)','O(kappa)']],
  'all_other_crossfamily_identifications_excluded_uses_written_normalization_and_H_recovery_argument':True,
  'original_closed_candidate_exhaustion_or_u0_infinity_not_claimed':True,'seconds':time.monotonic()-st}
'''
Path('code/first_I_resonant_finite_crossfamily_gluing.py').write_text(pre+'\n'.join(' '+line for line in body.splitlines())+post)
