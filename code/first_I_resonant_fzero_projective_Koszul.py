"""Finite localized Koszul filtration for the resonant f=0 family."""
from pathlib import Path
import json,itertools,time
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from apolar_finite_filtration_basis_trace import certify
from first_I_resonant_fzero_uniform_Koszul import echelon,null,point_quadratic

def verify_primitive_fzero(root):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);F=NativeQuadraticFunctionField(B,2);h=F(B(hs));r=F.generator;model=build_candidate(root,F,h,r);tensors=original_tensors(model,F)
 scale=(64+44*r)*h**6+4*h**3+20*r-28
 for tensor in tensors:
  tensor['tensor']=[scale*v for v in tensor['tensor']]
  tensor['relation_frame']=[[scale*v for v in row]for row in tensor['relation_frame']]
 model['V']=[scale*v for v in model['V']];model['P']=scale**3*model['P'];model['auxiliary_denominator']=F.one
 delta=3-2*r;cc=model['P']/(h**6*(h**3-delta)**2*(h**3-delta**2));assert cc
 for leaf in [cc.a,cc.b]:assert all(not any(ex)for pol in [leaf.real,leaf.imag,leaf.den]for ex in pol.monoms())
 assert cc==12288+8704*r
 xx,yy=model['x'],model['y'];alpha=3+2*r;delta=3-2*r;u=h**3
 assert xx*yy-17==alpha*(1+alpha)*(u-delta)*(u-delta**2)/u
 X,Y=S.symbols('X Y');G=8*X**3-X*X*Y*Y-70*X*Y+8*Y**3+343;discriminant=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27
 assert S.expand(G+2*discriminant-(X*Y-17)**2)==0
 for v in model['V']:
  for leaf in [v.a,v.b]:assert leaf.den.total_degree()==0
 print('PASS_EXACT_PRIMITIVE_PROJECTIVE_P_FACTOR_CONSTANT_12288_PLUS_8704r',flush=True)
 original=tensors[0];R=original['relation_frame'];W=original['tensor'];print('ORIGINAL_FZERO_MODEL_READY',time.monotonic()-st,flush=True)
 errors=[]
 for chart in [0,3]:
  try:Q,psi,up,um=point_quadratic(F,R,chart);break
  except (AssertionError,StopIteration,ZeroDivisionError) as exc:errors.append([chart,type(exc).__name__,str(exc)])
 else:raise AssertionError(('NO_POINT_CHART',errors))
 print('POINT_QUADRATIC_READY','collapsed',Q is F,time.monotonic()-st,flush=True)
 p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
 def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def leaf(v,at):return (scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
 def ksample(v,at):return(leaf(v.a,at)+rm*leaf(v.b,at))%p
 for at in range(2,30):
  try:
   if Q is F:qm=0;sample=lambda v:ksample(v,at)
   else:
    qs=S.sqrt_mod(ksample(Q.square,at),p,all_roots=True)
    if not qs:continue
    qm=int(qs[0]);sample=lambda v:(ksample(v.a,at)+qm*ksample(v.b,at))%p
   assert sample(Q(model['P']));assert all(sample(v) or True for v in psi);break
  except (ZeroDivisionError,ValueError):continue
 else:raise AssertionError('NO_SAMPLE')
 RQ=[[Q(c)for c in row]for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;pnt=ker[0];j=next(j for j in [chart,3-chart,1,2]if pnt[j]);return[c/pnt[j]for c in pnt]
 points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[chart]for c in psi];v=first
 for j in range(4):points.append(v);v=nextpoint(v)
 assert Q is F
 assert points[2]==[F.one,(1+r)*h,-(3-2*r)/h**2,(1-r)/h]
 assert points[3]==[F.one,-(1+r)*h,-(3-2*r)/h**2,-(1-r)/h]
 assert v==first;print('CYCLE_EXACT_DISTINCT',sum(not any(point==old for old in points[:j])for j,point in enumerate(points)),'SAMPLED',[list(map(sample,point))for point in points],flush=True);assert points[2]==points[4] and points[3]==points[5];assert len({tuple(sample(c)for c in point)for point in points})==4
 print('FOUR_DISTINCT_POINTS_TWO_PERIODIC_READY',time.monotonic()-st,flush=True)
 ref=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json').read_text());spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
 def encode(v):
  if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return[encode(v.a),encode(v.b)]
 assert Q is F and len(norms)==197 and len(result['basis_trace'])==154
 # Gaussian conjugation transfers the complete localized filtration to the other sign.
 def conj_i(v):
  if isinstance(v,GaussianMultivariateFraction):return GaussianMultivariateFraction(v.K,v.real,-v.imag,v.den,False)
  return NativeQuadraticFraction(v.F,conj_i(v.a),conj_i(v.b))
 assert all(conj_i(a)==b for a,b in zip(W,tensors[1]['tensor']))
 assert all(conj_i(a)==b for row,other in zip(R,tensors[1]['relation_frame']) for a,b in zip(row,other))
 polys={}
 def put(p):
  assert p;polys[str(p)]=p
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(v.den)
  else:walk(v.a);walk(v.b)
 for v in model['V']+W+[model['P'],model['auxiliary_denominator']]+[v for row in points for v in row]:walk(v)
 for v in [model['P'],model['auxiliary_denominator']]+norms:
  nn=full_norm(v);assert nn;walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
 factors={}
 for pol in polys.values():
  d=pol.to_dict();degree=max(ex[0]for ex in d);pp=fmpq_poly([d.get((j,),0)for j in range(degree+1)])
  for fac,mul in pp.factor()[1]:
   if fac.degree()>0:fac=fac/fac.leading_coefficient();factors[tuple(map(str,fac.coeffs()))]=fac
 D=fmpq_poly([1])
 for key in sorted(factors,key=lambda k:(len(k),k)):D*=factors[key]
 assert D.gcd(D.derivative()).degree()==0
 return {'status':'PASS_PRIMITIVE_PROJECTIVE_FZERO_FINITE_KOSZUL_GENERIC_LOCALIZATION','primitive_P_factorization':'(12288+8704*r)*h^6*(h^3-delta)^2*(h^3-delta^2)','primitive_V_polynomial_in_h':True,'exact_resonant_discriminant_identity':'G+2*Disc=(x*y-17)^2','exact_parameter_xy_minus17_factorization':'alpha*(1+alpha)*(h^3-delta)*(h^3-delta^2)/h^3','primitive_V':[encode(v)for v in model['V']], 'primitive_P_constant':encode(cc),'chart':chart,'collapsed_auxiliary_quadratic':True,'embedding':[p,im,rm,at,qm],'four_distinct_two_periodic_points':True,'points':[[encode(v)for v in row]for row in points],'finite_filtration':result,'unit_norms':len(norms),'Gaussian_conjugation_transfers_all_original_tensor_and_relation_coefficients':True,'all_localization_factors':[list(k)for k in sorted(factors,key=lambda k:(len(k),k))],'factor_count':len(factors),'squarefree_D_degree':D.degree(),'D_coefficients':list(map(str,D.coeffs())),'exact_localization_covers_all_original_coordinate_tensor_point_denominators_and_all197_norm_numerators':True,'uniform_AS_conclusion_uses_written_localized_finite_filtration_argument':True,'excluded_closed_roots_classified':False,'seconds':time.monotonic()-st}
