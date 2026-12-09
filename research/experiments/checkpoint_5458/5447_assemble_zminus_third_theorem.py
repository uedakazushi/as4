from pathlib import Path
import inspect,json,gzip
import sys
sys.path.insert(0,'code')
from first_I_resonant_fzero_uniform_Koszul import point_quadratic
header='''"""All closed AS points of the Sunit orbit surface at z=-1/3.

Original global tensors are rebuilt. Modular split fibers give positive
local unit minors only; all rank upper bounds come from exact QQ identities.
"""
from pathlib import Path
import json,time,itertools,functools
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
from first_I_resonant_fzero_uniform_Koszul import null,echelon
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError

def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]

'''
p=Path('work/5437_zminus_third_generic_point.py').read_text();b=p.index("m=construct_homogeneous_candidate_model('.')");e=p.index("print('SCALED_ORIGINAL_256_TENSOR_READY'");body=p[b:e]
body=body.replace("construct_homogeneous_candidate_model('.')","construct_homogeneous_candidate_model(root)")
body=body.replace("print('SCALED_ORIGINAL_6_RELATIONS_READY',time.monotonic()-st,flush=True)","")
# Omit work cache and its encoder; retain exact CSS inverse and basis reconstruction.
b2=p[p.index('CSS=[['):p.index("print('SYMPLECTIC_RELATION_FRAME_NORMALIZED'")]
setup='''st=time.monotonic();vs=sp.Symbol('v');K=GaussianMultivariateFunctionField(vs);F=IteratedQuadraticAlgebra(K,3);U=F(-7)+4*F.generator;V=F(K(vs));r=F(K(sp.I))*F.generator/3;z=r*r;UU,VV=U,V
assert U*U+14*U+1==F.zero and z==F(-1)/3
alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1
assert alpha*alpha*z*z+2*b*z+T==F.zero
cc=-(16*U*U-10*U*V+V*V+6*U-1+(8*U*U-10*U*V+3*V*V+6*U-4*V+1)*z)/(8*U*(U-1));ii=F(K(sp.I))
'''
helper=header+'def build_scaled_exception_model(root):\n'+''.join(' '+line+'\n'for line in (setup+body+b2+'return locals()').splitlines())+'\n'
src=inspect.getsource(point_quadratic).replace('def point_quadratic(F,R,chart):','def scaled_point_quadratic(F,R,U,chart):').replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,U,F(F.base(sp.I)),z];um=[z,U,-F(F.base(sp.I)),z]').replace('NativeQuadraticFunctionField(F,disc)','IteratedQuadraticAlgebra(F,disc)')
helper+=src+'\n'
helper+='''def construct_exception_filtration(root):
 st=time.monotonic();d=build_scaled_exception_model(root);F,U,R,W=[d[k]for k in ['F','U','R','W']];Q,psi,up,um=scaled_point_quadratic(F,R,U,0);RQ=[[Q(c)for c in row]for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;pnt=ker[0];j=next(j for j in [0,3,1,2]if pnt[j]);return[c/pnt[j]for c in pnt]
 points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[0]for c in psi];v=first
 for j in range(4):points.append(v);v=nextpoint(v)
 assert v==first and all(points[j]!=points[k]for j in range(6)for k in range(j))
 return locals()

def verify_exception_generic(root,model,literal):
 st=time.monotonic();d,F,W,Q,points=[model[k]for k in ['d','F','W','Q','points']];p,im,at,rm,qm=1009,469,3,149,215
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,roots):
  if isinstance(v,GaussianMultivariateFraction):
   pol=lambda pp:sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
   return(pol(v.real)+roots[0]*pol(v.imag))*pow(pol(v.den),-1,p)%p
  return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
 assert(im*im+1)%p==0 and(rm*rm-3)%p==0 and(qm*qm-ev(Q.square,[im,rm]))%p==0
 sample=lambda v:ev(v,[im,rm,qm]);ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197 and len(result['basis_trace'])==154 and all(full_norm(v)for v in norms)
 assert json.loads(json.dumps(result))==literal['finite_filtration'];assert [[encode(v)for v in row]for row in points]==literal['points'];assert encode(Q.square)==literal['point_extension_square']
 polys={}
 def put(pol):
  assert pol
  if pol.degrees()!=(0,):polys[str(pol)]=pol
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(v.den)
  else:walk(v.a);walk(v.b)
 for v in W+[v for row in d['R']for v in row]+[v for row in points for v in row]+[Q.square]:walk(v)
 for v in norms+[Q.square]:
  nn=full_norm(v);walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
 factors={}
 for pp in polys.values():
  dic=pp.to_dict();degree=int(pp.degrees()[0]);q=fmpq_poly([dic.get((j,),0)for j in range(degree+1)])
  for fac,mul in q.factor()[1]:
   if fac.degree()>0:fac/=fac.leading_coefficient();factors[tuple(map(str,fac.coeffs()))]=fac
 D=fmpq_poly([1])
 for key in sorted(factors,key=lambda k:(len(k),k)):D*=factors[key]
 assert list(map(str,D.coeffs()))==literal['D_coefficients'] and D.degree()==78
 return {'status':'PASS_ORIGINAL_GENERIC_EXCEPTION_CURVE_197_KOSZUL_IDENTITIES','finite_filtration':result,'D_degree':78,'D_factor_count':len(factors),'all197_exact_norms_nonzero':True,'seconds':time.monotonic()-st}

def verify_exception_reflection(model,literal):
 st=time.monotonic();d=model['d'];F,U,V=[d[k]for k in ['F','U','V']];K=d['K'];D=fmpq_poly([fmpq(c)for c in literal['D_coefficients']]);J=(V+1-U)/U
 def pp(p):
  assert not p.imag and p.den.degrees()==(0,);q=p.real/p.den.leading_coefficient();dic=q.to_dict();return fmpq_poly([dic.get((j,),0)for j in range(int(q.degrees()[0])+1)])
 evD=F.zero
 for co in reversed(D.coeffs()):evD=evD*J+F(K(sp.Rational(int(co.numerator),int(co.denominator))))
 DJ=pp(full_norm(evD));common=D.gcd(DJ);common/=common.leading_coefficient()
 allowed=fmpq_poly([1])
 for pol in [-4*U+3*V-1,V*(1+V-U)-U,U*(1+V-U)**3-V**3,((U-V)**2-4*U)*(2*U-V+1)**2,((U-V)**2-8*U)*(8*U*U-8*U*V+V*V+40*U-6*V+1)]:allowed*=pp(full_norm(pol))
 bad=common
 while(g:=bad.gcd(allowed)).degree()>0:bad=bad//g
 expected=fmpq_poly([1])
 for coeffs in literal['residual_factors']:expected*=fmpq_poly([fmpq(c)for c in coeffs])
 expected/=expected.leading_coefficient();bad/=bad.leading_coefficient();assert bad==expected and bad.degree()==12
 # Actual J changes U to U^-1 and r to -r, precisely the sqrt3 conjugate branch.
 assert U.conjugate()==F.one/U and d['r'].conjugate()==-d['r']
 return {'status':'PASS_EXACT_REFLECTION_NORM_COVER_EXCEPT_FOUR_IRREDUCIBLES','common_degree':int(common.degree()),'residual_degree':12,'residual_factors':literal['residual_factors'],'seconds':time.monotonic()-st}

def verify_exception_local(root,model,literal,generic):
 st=time.monotonic();W,Q,points=[model[k]for k in ['W','Q','points']];ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));table={int(j):tuple(v)for j,v in ref['filtration'].items()};reports=[]
 for loc in literal['local_covers']:
  q=fmpq_poly([fmpq(c)for c in loc['factor']]);fs=q.factor()[1];assert len(fs)==1 and fs[0][1]==1 and fs[0][0].degree()==q.degree()
  p,at=loc['prime'],loc['parameter_root'];assert sp.isprime(p)
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  assert sum(rat(c)*pow(at,j,p)for j,c in enumerate(q.coeffs()))%p==0
  def ev(v,roots):
   if isinstance(v,GaussianMultivariateFraction):
    pol=lambda pp:sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
    return(pol(v.real)+roots[0]*pol(v.imag))*pow(pol(v.den),-1,p)%p
   return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
  embeddings=[]
  for im,rm in itertools.product(map(int,sp.sqrt_mod(-1,p,all_roots=True)),map(int,sp.sqrt_mod(3,p,all_roots=True))):
   qs=list(map(int,sp.sqrt_mod(ev(Q.square,[im,rm]),p,all_roots=True)));assert len(qs)==2 and all(qs);embeddings.extend([im,rm,qm]for qm in qs)
  assert embeddings==loc['embeddings'] and len(embeddings)==8
  field=Product(p,8);image=lambda v:field.vec([ev(v,e)for e in embeddings]);pp=[[image(v)for v in row]for row in points];ww=[image(Q(v))for v in W];spaces={int(j):[pp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
  def unit(nn):
   if not nn:raise NonUnitPivotError('zero full split norm')
  result=certify(ww,field,lambda v:v.v[0],p,spaces,pp,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert result['basis_trace']==generic['finite_filtration']['basis_trace'] and json.loads(json.dumps(result))==loc['finite_filtration'];assert norms==loc['all197_norms'] and len(norms)==197 and all(norms)
  reports.append({'factor':loc['factor'],'prime':p,'parameter_root':at,'all8_embeddings':embeddings,'all197_norm_values_nonzero':True,'all154_generic_rank_upper_bounds_matched':True})
 return {'status':'PASS_ALL_FOUR_LOCAL_CLOSED_AS_UNIT_COVERS','covers':reports,'finite_field_zero_used_for_charzero_upper_bound':False,'seconds':time.monotonic()-st}

def verify_zminus_third_all_closed(root,literal):
 st=time.monotonic();model=construct_exception_filtration(root);generic=verify_exception_generic(root,model,literal);reflection=verify_exception_reflection(model,literal);local=verify_exception_local(root,model,literal,generic)
 return {'status':'PASS_ZMINUS_THIRD_ALL_CLOSED_AS_AND_COMPLETE_CLASSIFICATION','generic':generic,'reflection':reflection,'local':local,'all_closed_AS_on_stated_open':True,'class_parameter':'v after choosing u=-7+4sqrt3','Aut':'Gm','opposite_Nakayama_signs_separate':True,'full_AS4_complete':False,'seconds':time.monotonic()-st}
'''
Path('code/first_I_tzero_zminus_third_all_closed.py').write_text(helper)
point=json.load(open('work/5437_zminus_third_generic_point.json'));generic=json.load(gzip.open('work/5439_zminus_third_generic_filtration.json.gz'));locs=json.load(open('work/5445_zminus_third_local_unit_cover.json'))['results'];gcd=json.load(open('work/5444_zminus_third_reflection_gcd.json'));D=json.load(open('work/5443_zminus_third_localization.json'))
lit={'finite_filtration':generic['finite_filtration'],'points':generic['points'],'point_extension_square':point['point_square'],'D_coefficients':D['D_coefficients'],'residual_factors':[row[0]for row in gcd['residual_bad_factors']],'local_covers':locs};Path('work/5447_zminus_third_all_closed_literals.json').write_text(json.dumps(lit,indent=2)+'\n')
print('PERMANENT_HELPER_AND_LITERAL_READY')
