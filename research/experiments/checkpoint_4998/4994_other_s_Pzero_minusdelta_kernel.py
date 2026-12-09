from pathlib import Path
import sys,json,time
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon,null
st=time.monotonic();typed=json.load(open('work/4981_other_s_exception_regular_coordinates_verified.json'));B=GaussianMultivariateFunctionField(S.Symbol('constant'));F=IteratedQuadraticAlgebra(B,2);r=F.generator;im=F(S.I);a=(1273-900*r)/2116;delta=3-2*r;C=(835-592*r)/2116;k=(40*r-57)/7
reports=[]
for sign in [1,-1]:
 z=sign*im*(25-18*r)/46;assert z*z==-a and (z*z-C*k)/(z*z-C)==-delta
 def rat(c):return F(S.Rational(c))
 def poly(cs):return sum(((rat(x)+r*rat(y))*z**j for j,(x,y)in enumerate(cs)),F.zero)
 values=[]
 for row in typed['fractions'][:512]:
  den=poly(row['denom']);assert full_norm(den);values.append(poly(row['numer'])/den)
 W=[values[ix[0]]+im*values[ix[1]]for ix in typed['W']];M2=[[W[16*i+j]for j in range(16)]for i in range(16)];M1=[[W[64*i+j]for j in range(64)]for i in range(4)];red2,piv2=echelon(M2,16,F);red1,piv1=echelon(M1,64,F);print('ACTUAL_EXACT_RANKS',sign,len(piv2),len(piv1),piv2,flush=True);assert len(piv2)==4 and len(piv1)==3
 assert all(not v for row in red2[4:]for v in row)
 ker=null(list(map(list,zip(*M1))),4,F);assert len(ker)==1
 print('EXACT_FIRST_FLAT_KERNEL',sign,[(str(B.to_sympy(v.a)),str(B.to_sympy(v.b)))for v in ker[0]],flush=True)
 reports.append({'sign':sign,'exact_second_flattening_rank':4,'exact_first_flattening_rank':3,'nonzero_top':any(W),'second_flattening_pivot_columns':piv2,'all_256_source_coefficients_exactly_specialized':True});print('PASS_EXACT_PZERO_MINUSDELTA_TOP_RANK4',sign,piv2,time.monotonic()-st,flush=True)
Path('work/4994_other_s_Pzero_minusdelta_kernel_verified.json').write_text(json.dumps({'status':'PASS_EXACT_PZERO_MINUSDELTA_SECOND_FLATTENING_RANK4','all_both_z_branches_and_all_r_i_conjugates':True,'reports':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
