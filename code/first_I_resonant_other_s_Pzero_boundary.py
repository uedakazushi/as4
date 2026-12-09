"""Exact constant-field rank defects of the other-s finite-projection Pzero boundary."""
import time
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon,null

def verify_Pzero_boundary(typed):
 st=time.monotonic();B=GaussianMultivariateFunctionField(S.Symbol('constant'));F=IteratedQuadraticAlgebra(B,2);r=F.generator;im=F(S.I);a=(1273-900*r)/2116;delta=3-2*r;C=(835-592*r)/2116;k=(40*r-57)/7;reports=[]
 for sign in [1,-1]:
  z=sign*im*(25-18*r)/46;assert z*z==-a and (z*z-C*k)/(z*z-C)==-delta
  def rat(c):return F(S.Rational(c))
  def poly(cs):return sum(((rat(x)+r*rat(y))*z**j for j,(x,y)in enumerate(cs)),F.zero)
  values=[]
  for row in typed['fractions'][:512]:
   den=poly(row['denom']);assert full_norm(den);values.append(poly(row['numer'])/den)
  W=[values[ix[0]]+im*values[ix[1]]for ix in typed['W']];M2=[[W[16*i+j]for j in range(16)]for i in range(16)];M1=[[W[64*i+j]for j in range(64)]for i in range(4)];red2,piv2=echelon(M2,16,F);red1,piv1=echelon(M1,64,F);assert len(piv2)==4 and len(piv1)==3
  kernel=null(list(map(list,zip(*M1))),4,F);expected=[-sign*im,-delta,-sign*im,F.one];assert kernel==[expected];assert all(not sum((expected[i]*M1[i][j]for i in range(4)),F.zero)for j in range(64))
  M3=[[W[4*i+j]for j in range(4)]for i in range(64)];assert all(M3[i][j]==im*W[64*j+i]for i in range(64)for j in range(4));red3,piv3=echelon(M3,4,F);assert len(piv3)==3 and any(W)
  reports.append({'z_sign':sign,'exact_flattening_ranks':[3,4,3,1],'first_flattening_kernel':['-sign*i','-delta','-sign*i','1'],'first_pivot_columns':piv1,'second_pivot_columns':piv2,'third_pivot_columns':piv3,'all256_primitive_coefficients_regular_and_specialized_exactly':True,'all_r_and_Gaussian_conjugates_follow_from_exact_field_identities':True});print('PASS_PZERO_MINUSDELTA_EXACT_TOP_RANKS_3_4_3_1_AND_KERNEL',sign,time.monotonic()-st,flush=True)
 return {'status':'PASS_OTHER_S_PZERO_MINUSDELTA_TOP_DEGENERATE_EXACT_RANKS_3_4_3_1','both_z_branches':reports,'scope':'Only this explicit candidate top tensor; the same projection has other AS candidates.','seconds':time.monotonic()-st}
