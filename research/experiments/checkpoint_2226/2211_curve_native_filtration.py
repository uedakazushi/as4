import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
z=s.Symbol('z',real=True);t=z-z**3;a,b,c,d=Y;rec=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json'));column=[s.sympify(co,locals={'z':z})for co in rec['polynomial_kernel_column_3z_scaled']];C=s.zeros(12)
for co,(j,k)in zip(column,PAIRS):C[j,k]=co;C[k,j]=-co
frame=s.Matrix.hstack(*[tensor_quad(q)for q in [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+t*a*b+a*c]],*[s.I*co for co in WEDGES]);WW=(frame*C*frame.T).applyfunc(s.expand)
uplus=[0,0,1,s.I];uminus=[0,0,1,-s.I];gamma=[0,0,1,0];delta=[0,0,0,1];h=[1,z,0,0];h0=[1,1/(3*z),0,0];h1=[1,z,0,s.I*(z*z-1)];g=[1,1/(3*z),0,s.I*(z*z/2-s.Rational(5,6))];h2=[1,z,0,-s.I*(z*z-1)];beta=[0,1,0,0]
spaces={0:[],1:[uplus],2:[uminus],3:[gamma,delta],4:[h1,uminus],5:[g,uminus],6:[h2,uplus],7:[h,gamma,delta],8:[h0,gamma,delta],9:s.eye(4).tolist()};points=[uplus,uminus,gamma,h1,g,h2,h,delta,beta];filtration={1:(0,0,1),2:(0,1,2),3:(1,2,4),4:(2,3,5),5:(2,4,6),6:(1,5,3),7:(3,6,8),8:(5,7,7),9:(8,8,9)}
K0=GaussianMultivariateFunctionField(z);F=NativeQuadraticFunctionField(K0,K0.zero);gpoly=K0(z*(z*z-1)*(3*z*z-1)).real;checked=[];extra=[]
def allowed(pp):
 if not pp:return False
 pp=pp/pp.leading_coefficient()
 while pp.total_degree()>0:
  gg=pp.gcd(gpoly)
  if gg.total_degree()==0:return False
  pp=pp//gg
 return True

def unit(co):
 pp=co.real*co.real+co.imag*co.imag
 if not allowed(pp)or not allowed(co.den):
  reason=str(K0.to_sympy(co));extra.append(reason);raise NonUnitPivotError(reason)
 checked.append(co)
prime=73;ii=27;zz=2
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(zz,int(mon[0]),prime)for mon,co in pp.to_dict().items())%prime
def sample(co):
 assert not co.b;xx=co.a;return(modpoly(xx.real)+ii*modpoly(xx.imag))*pow(modpoly(xx.den),-1,prime)%prime
result=certify(list(WW),F,sample,prime,spaces,points,filtration,9,unit_callback=unit,unit_pivot_search=True,flattening_pivots={1:([0,1,2,3],[42,11,10,40]),3:([42,11,10,40],[0,1,2,3])});norms=result.pop('pivot_norms');result['norm_count']=len(norms);result['rejected_pivots']=extra
witness={'scope':'NativeuniformfiltrationofapolaralgebraONLY;originalquadraticgenerationstillrequired','localization':'z*(z²-1)*(3z²-1)','points':[[str(co)for co in row]for row in points],'subspaces':{str(j):[[str(co)for co in row]for row in rows]for j,rows in spaces.items()},'filtration':filtration,'full':9,'result':result};Path('work/2211_curve_native_filtration.json').write_text(json.dumps(witness,indent=2)+'\n');print('UNIFORM_APOLAR_KOSZUL_FILTRATION_PASS',len(norms),flush=True)
