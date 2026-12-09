"""Fresh original rational curve candidates over QQ(sqrt2)(h), no AS claim."""
from pathlib import Path
import sys,json,time,itertools,functools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
st=time.monotonic();hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=NativeQuadraticFunctionField(base,2);h=K(base(hs));r=K.generator;Z=K.zero;O=K.one;u=h**3;v=4*u+3+2*r*(u-1);y=v/h**2;x=(1+v-u)/h;t=Z;s=4*u/((64+44*r)*u*u+4*u+20*r-28);f=Z;alpha=3+2*r;delta=3-2*r
assert alpha*delta==O;roots=[h,alpha*h,delta/h**2];assert sum(roots,Z)==y and sum((a*b for a,b in itertools.combinations(roots,2)),Z)==x
assert not(8*x**3-x*x*y*y-70*x*y+8*y**3+343)
data=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))
@functools.cache
def constant(a,b):return K(a)/b
def evaluator(names,values):
 context=fmpq_mpoly_ctx.get(tuple(names));powers={}
 def power(j,e):
  key=(j,int(e))
  if key not in powers:powers[key]=values[j]**int(e)
  return powers[key]
 def evaluate(ss):
  out=Z
  for ex,c in fmpq_mpoly(ss,context).to_dict().items():
   if any(e and not values[j]for j,e in enumerate(ex)):continue
   term=constant(int(c.numerator),int(c.denominator))
   for j,e in enumerate(ex):
    if e:term*=power(j,e)
   out+=term
  return out
 return evaluate
eval_aux=evaluator(['hh','v4','v5','x','y','t'],[h,s,f,x,y,t]);den=eval_aux(data['auxiliary_denominator']);assert den;uu,g,j=[eval_aux(q)/den for q in data['auxiliary_numerators']];assert not g and not j
V=[Z]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=O;V[1]=2*h*((y-2*h)*s+uu);V[3]=(y-2*h)*s-2*uu;V[6]=-uu;V[8]=h*uu;pc=evaluator(['x','y','t'],[x,y,t])
for index,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
 co=[pc(q)for q in row];V[index]=-sum((co[k]*V[k]for k in range(12)if k!=index),Z)/co[index]
assert all(not V[i]for i in [0,2,5,7,9,10])
for row in data['linear_rows']:assert not sum((pc(q)*v for q,v in zip(row,V)),Z)
qeval=evaluator(['v4','v5','hh','y','t'],[s,f,h,y,t])
for q in data['quadrics']:assert not qeval(q)
print('PASS_GENERIC_F_ZERO_BOTH_CONSTRUCTED_QUADRICS_AND_ALL_THREE_L',time.monotonic()-st,flush=True)
C=[[Z]*12 for i in range(12)]
for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=sum((pc(q)*v for q,v in zip(row,V)if q!='0'),Z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return O
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
P=pf(tuple(range(6)));assert P
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),('ORIGINAL_BORDER_PFAFFIAN_REJECTED',i,j)
print('PASS_GENERIC_F_ZERO_ORIGINAL_PUNIT_AND_ALL15_BORDER_PFAFFIANS',time.monotonic()-st,flush=True)
rc=fmpq_mpoly_ctx.get(('r',));rr=rc.gens()[0]
def specialize_base(q):
 assert not q.imag;den=q.den(1);assert den;return q.real(1)/den
def at1(q):return rc.constant(specialize_base(q.a))+rr*specialize_base(q.b)
sample=json.load(open('work/4860_symmetry_branch_n7_original_verified.json'));assert all(at1(q)==fmpq_mpoly(ss,rc)for q,ss in zip(V,sample['V']));assert at1(P)==fmpq_mpoly(sample['original_P'],rc)
def encode_base(q):return {'real_numerator':str(q.real),'imaginary_numerator':str(q.imag),'denominator':str(q.den)}
def encode(q):return {'a':encode_base(q.a),'b':encode_base(q.b)}
report={'status':'PASS_GENERIC_SYMMETRY_CURVE_F_ZERO_ORIGINAL_CANDIDATE_AND_REGULAR_N7_AS_SPECIALIZATION','field':'QQ(i)(h)[r]/(r^2-2), all imaginary coefficients zero','coefficient_curve':'8*x^3-x^2*y^2-70*x*y+8*y^3+343=0','cubic_roots':['h','(3+2*r)*h','(3-2*r)/h^2'],'coordinate_formula':{'u':'h^3','v':'4*u+3+2*r*(u-1)','x':'(1+v-u)/h','y':'v/h^2','s':'4*u/((64+44*r)*u^2+4*u+20*r-28)','f':'0'},'V':[encode(q)for q in V],'P':encode(P),'all15_original_border_Pfaffians_zero':True,'both_constructed_quadrics_zero':True,'all_three_original_linear_forms_zero':True,'all12_coordinates_and_P_regular_at_h1_and_equal_original_n7_sample':True,'n7_sample_Koszul_AS_by_completed707':True,'generic_AS_semicontinuity_argument_still_requires_written_proof':True,'all_closed_AS_sufficiency_or_exhaustion_proved':False,'seconds':time.monotonic()-st};Path('work/4867_generic_symmetry_curve_original_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
