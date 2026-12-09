from pathlib import Path
import sympy as S,json,time,sys,itertools,functools
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
st=time.monotonic();h=S.Symbol('hh');A9=8*h**9+36*h**6+36*h**3+9;alpha=S.CRootOf(A9,0);K=S.QQ.algebraic_field(S.I,alpha);a=K.from_sympy(alpha);ii=K.from_sympy(S.I);z=a**3;xx=K.one/a-a*a
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):
  if isinstance(v,type(K.one)):return v
  try:return K.convert(v)
  except Exception:return K.from_sympy(S.sympify(v))
BA=Adapter();data=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));lin=json.load(open('work/3754_homogeneous_axis_V.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));records=[]
def evh(q):
 n,d=S.cancel(S.sympify(q,locals={'hh':h})).as_numer_denom()
 def ev(p):return sum((K.convert(c)*a**int(m[0])for m,c in S.Poly(p,h,domain=S.QQ).terms()),K.zero)
 de=ev(d);assert de;return ev(n)/de
for kind in['finite','infinity']:
 sv=-(4*z+K.one)/(2*(6*z*z+11*z+K.convert(3)))if kind=='finite'else K.one;rv=K.one if kind=='finite'else K.zero
 gamma=-((2*z*z+11*z+K.convert(9))*sv*sv+2*(z+K.convert(3))*sv*rv+rv*rv)/(a*(2*z+K.one));F=NativeQuadraticFunctionField(BA,gamma);fv=F.generator
 assert gamma
 def lift(c):return NativeQuadraticFraction(F,c,K.zero)
 assert not(lift((2*z*z+11*z+K.convert(9))*sv*sv+2*(z+K.convert(3))*sv*rv+rv*rv)+lift(a*(2*z+K.one))*fv*fv)
 assert not(lift(a*a*((10*z+K.convert(11))*sv*sv+4*(K.one-z)*sv*rv))+lift((2*z+K.one)*(4*z+K.one))*fv*fv)
 V=[lift(evh(row[0])*sv+evh(row[2])*rv)+lift(evh(row[1]))*fv for row in lin['V']];assert V[4]==lift(sv)and V[5]==fv and V[11]==lift(rv);C=[[F.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=F.zero
  for p,v in zip(row,V):
   val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=lift(val)*v
  C[i][j]=co;C[j][i]=-co
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return F.one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
 P=pf(tuple(range(6)));assert P.norm()
 for j,k in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(j,k))
 rec={'kind':kind,'V11':int(kind=='finite'),'principal_Pf_norm_nonzero':bool(P.norm()),'all15_border_Pf_zero':True,'field_degree':int(K.mod.degree()),'seconds':time.monotonic()-st};records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True)
Path('work/3756_projective_A9_candidates.json').write_text(json.dumps({'status':'PASS_ACTUAL_FINITE_AND_INFINITY_RANK6_PUNIT_CANDIDATES_NOT_AS_YET','records':records},indent=2)+'\n')
