from pathlib import Path
import sys,json,time,functools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_full_candidates import verify_full_models
st=time.monotonic();root=Path.cwd();models=verify_full_models(root);hs=S.Symbol('h');base=GaussianMultivariateFunctionField(hs);K=IteratedQuadraticAlgebra(base,2);h=K(base(hs));r=K.generator;alpha=3+2*r;delta=3-2*r;L=1+alpha;x=alpha*h*h+(1+delta)/h;y=L*h+delta/h**2;hp=delta/h
assert alpha*hp**2+(1+delta)/hp==y and L*hp+delta/hp**2==x
family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());reflection=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]
def coefficients(H,Y):
 result=[]
 for text in family['quadrics']:
  out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
  for(es,ef,eh,ey,et),co in fmpq_mpoly(text,qc).to_dict().items():
   if not et:out[(int(es),int(ef))]+=K(int(co.numerator))/int(co.denominator)*H**int(eh)*Y**int(ey)
  result.append([out[e]for e in [(2,0),(1,0),(0,2),(0,0)]])
 (a,b,c,d),(e,f,g,j)=result;assert not j
 return a*g-e*c,b*g-f*c,d*g
records=[]
for rec in models['models']:
 Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));F=IteratedQuadraticAlgebra(Et,decode(rec['f_square_in_full_rank2_s_algebra'],Et));V=[decode(q,F)for q in rec['V']];Z=F.zero
 @functools.cache
 def parameter(text):return sum((F(int(co.numerator))/int(co.denominator)*F(x)**int(a)*F(y)**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),Z)
 raw=[sum((parameter(q)*v for q,v in zip(row,V)if q!='0'),Z)for row in reflection['reflection_T']];assert full_norm(raw[11]);new=[v/raw[11]for v in raw];H=[h,alpha*h,delta/h**2][rec['root_index']];Hnew=1/H;assert -(new[3]-F(x)*new[4]-2*new[6])/(2*new[4])==F(Hnew)
 A,B,C=coefficients(Hnew,x);Snew=new[4];assert not Snew.b
 zz=2*Et(A)*Snew.a+Et(B);assert zz*zz==Et(B*B-4*A*C)
 out={'root_index':rec['root_index'],'raw_v11_unit':True,'marked_root_inverted':True,'new_s_is_in_mu2_invariants':True,'new_discriminant_coordinate':encode(zz),'new_s':encode(Snew.a)}
 if rec['root_index']==2:
  assert not zz.a and zz.b
  T=lambda H,Y:H**2*(H+Y)**2*(2*H**3-H**2*Y+1)**2
  ratio=hp**3/T(Hnew,x)/(h**3/T(H,y))*zz.b;plus=delta**2/h**4
  assert ratio==plus or ratio==-plus
  sign=1 if ratio==plus else -1
  out['hyperelliptic_Z_reflection_sign']=sign;out['Znew_over_Zold']=encode(ratio);out['elliptic_reflection']=f'(u,Y)->(delta^3/u,{sign}*delta^3*Y/u^2)'
  print('PASS_ACTUAL_THIRD_REFLECTION_SIGN',sign,flush=True)
 records.append(out)
 print('PASS_FRESH_FULL_MODEL_REFLECTION',rec['root_index'],time.monotonic()-st,flush=True)
report={'status':'PASS_ACTUAL_ORIGINAL_REFLECTION_ON_ALL_THREE_RESONANT_CLASS_COVERS','models':records,'seconds':time.monotonic()-st,'full_cross_coefficient_classification_proved':False}
Path('work/4906_resonant_reflection_class_cover_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
