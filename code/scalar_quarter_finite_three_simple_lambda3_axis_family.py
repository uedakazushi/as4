"""Rational two-parameter tensors on the conditional lambda3 A-axis branch.

Every Schur equation and cyclic coefficient is reconstructed over characteristic
zero. Coverage of all lambda3 candidates is not a conclusion of this module.
"""
import json,time
from pathlib import Path
from functools import lru_cache
from itertools import product
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import QuadraticFunctionField
ROOT=Path(__file__).resolve().parents[1]
def build_family(verify_kernel=True):
 start=time.monotonic();r,z,T=s.symbols('r s T');K0=s.QQ_I.frac_field(r,z);F=QuadraticFunctionField(s.Poly(T*T-r*r+z*z-1,T,domain=K0));cf=lambda p:F.from_sympy(s.sympify(p));one=F.one;zero=F.zero;A2=cf(-8*z*z*(r-z-1)**2/((r-z)*(z+1)));u=cf((T+r-z-1)/(4*z*(r-z)*(r-z-1)));c=cf(((r+1)*T-r*r-r*z+2*r+2*z*z+z-1)/(8*z*(r-z-1)));h13=-one/4-cf((r-z)/2)*u;h3=cf(r/(z+1))*(one+2*h13+2*c);h10=c+one/2-cf((r-z)/2)*u+one/(A2*u);odd={2,3,4,5,7,8,9,10,13};values={0:one,1:cf(r),6:cf(z),2:u,3:h3,4:2*c+one,5:c,7:-u,8:2*h10,9:h10+h13+c+one/4,10:h10,13:h13};D=build_model(verify_kernel,'simple3_lambda3');v=D['symbols'];R=D['ring'];RC,*_=ring(list(v),s.QQ_I)
 def evaluate(p,parity):
  ans=zero
  for mon,co in p.terms():
   od=sum(mon[j]for j in odd);assert od%2==parity;term=cf(p.ring.domain.to_sympy(co))*A2**((od-parity)//2)
   for j,e in enumerate(mon):
    if e:term*=values[j]**e
   ans+=term
  return ans
 @lru_cache(maxsize=2000)
 def entry(expr,parity):return evaluate(RC.from_expr(s.expand(expr)),parity)
 X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];C=D['matrix'];AM=C.extract(X,X).subs({v[0]:1,v[1]:r,v[6]:z});AI0=DM.from_Matrix(AM).convert_to(K0).inv().to_Matrix();assert(AM*AI0-s.eye(6)).applyfunc(s.cancel)==s.zeros(6);AI=[[cf(p)for p in row]for row in AI0.tolist()];BX=[[entry(C[j,k],1)for k in Y]for j in X];BY=[[entry(C[j,k],1)for k in X]for j in Y]
 @lru_cache(maxsize=36)
 def schur(j,k):return A2*sum((BY[j][a]*AI[a][b]*BX[b][k]for a in range(6)for b in range(6)if BY[j][a]and AI[a][b]and BX[b][k]),zero)
 for index,(j,k)in zip((11,12,14),((0,1),(0,2),(1,2))):
  assert s.expand(C[Y[j],Y[k]]-v[index])==0;values[index]=schur(j,k)
 for j,k in product(range(6),repeat=2):assert entry(C[Y[j],Y[k]],0)==schur(j,k)
 P=evaluate(D['pfaffian'],1);assert P and A2
 for name,parity in(('odd_quadratics',1),('even_quadratics',0)):
  data=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation'/(name+'.json')).read_text())
  for p in data['quadratic_polynomials']:assert evaluate(R.from_expr(s.sympify(p,locals=dict(zip(map(str,v),v)))),parity)==zero
 print('AXIS_SOURCE_ALL_SCHUR_Q_PASS',round(time.monotonic()-start,2),flush=True);WC=D['frame']*C*D['frame'].T;W=[]
 for j,k in product(range(16),repeat=2):
  count=sum(a==3 for a in(j//4,j%4,k//4,k%4));W.append(entry(WC[j,k],count%2)/A2**(count//2))
 ii=cf(s.I)
 for j in range(256):
  word=[j//64,j//16%4,j//4%4,j%4];left=word[1:]+word[:1];k=sum(a*4**(3-i)for i,a in enumerate(left));assert W[j]+ii*W[k]==zero
 RR=D['frame']*C[:,:6];relations=[]
 for j in range(16):
  row=[]
  for k in range(6):
   count=int(j//4==3)+int(j%4==3);colpar=int(k>=3);parity=(count+colpar)%2;row.append(entry(RR[j,k],parity)*A2**((parity-count-colpar)//2))
  relations.append(row)
 print('AXIS_SOURCE_W_R_TAU_PASS',round(time.monotonic()-start,2),flush=True);q=s.Symbol('q');K=s.QQ_I.frac_field(q,z);qq=K.from_sympy(q);ss=K.from_sympy(z);rf=(qq*(ss+1)+(ss-1)/qq)/2;tf=(qq*(ss+1)-(ss-1)/qq)/2;assert tf*tf==rf*rf-ss*ss+1
 @lru_cache(maxsize=3000)
 def base(co):
  def poly(p):return sum((K.convert(c,s.QQ_I)*rf**a*ss**b for (a,b),c in p.terms()),K.zero)
  return poly(co.numer)/poly(co.denom)
 @lru_cache(maxsize=1000)
 def convert(co):
  ans=K.zero
  for c in co.rep.to_list():ans=ans*tf+base(c)
  return ans
 WK=list(map(convert,W));RK=[[convert(co)for co in row]for row in relations];print('AXIS_RATIONAL_FIELD_MAP_PASS',round(time.monotonic()-start,2),flush=True)
 return {'field':K,'parameters':(q,z),'model':D,'original_r':rf,'original_T':tf,'odd_scale_squared':convert(A2),'PfSS_over_odd_scale':convert(P),'coordinates_over_odd_scale':{j:convert(co)for j,co in values.items()},'W_field':WK,'relations_field':RK,'W':s.Matrix(16,16,[K.to_sympy(co)for co in WK]),'relations':s.Matrix([[K.to_sympy(co)for co in row]for row in RK]),'quadratic_field':F,'quadratic_parameters':(r,z,T),'quadratic_odd_scale_squared':A2,'quadratic_PfSS_over_odd_scale':P,'quadratic_coordinates_over_scale':values,'quadratic_W_field':W,'quadratic_relations_field':relations}
