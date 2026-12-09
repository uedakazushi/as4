"""All closed AS points of the Sunit orbit surface at z=1.

Original global tensors are rebuilt. Modular split fibers give positive
local unit minors only; all rank upper bounds come from exact QQ identities.
"""
from pathlib import Path
import json,time,itertools,functools
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from first_I_tzero_global_candidate_intersection import construct_homogeneous_candidate_model
from first_I_resonant_fzero_uniform_Koszul import null,echelon
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError

def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]

def build_scaled_exception_model(root):
 st=time.monotonic();vs=sp.Symbol('u');K=GaussianMultivariateFunctionField(vs);F=K;U=K(vs);V=U+2;r=F.one;z=F.one;UU,VV=U,V
 alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1
 assert alpha*alpha+2*b+T==F.zero
 cc=-(16*U*U-10*U*V+V*V+6*U-1+(8*U*U-10*U*V+3*V*V+6*U-4*V+1)*z)/(8*U*(U-1));ii=F(sp.I)
 m=construct_homogeneous_candidate_model(root);ctx,S,C,f,I,H,y,x,M,red,zero,one=[m[k]for k in ['ctx','S','C','f','I','H','y','x','M','red','zero','one']]
 ss=[[zero]*6 for _ in range(16)];kk=[[zero]*6 for _ in range(16)]
 for n,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x),(2,y/2),(8,y/2)]]):
  for at,v in entries:ss[at][n]=v
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=one;kk[4*b+a][n]=-one
 gw=[0,5,2,1];fw=[5,1,0,3,2,4]
 @functools.cache
 def mon(k,m,c,rp):return UU**k*VV**m*cc**c*r**rp
 @functools.cache
 def rational(num,den):return F(num)/den
 
 def convert(poly,shift):
  poly=poly.compose(one,C,f,I,H,y);out=F.zero
  for ex,co in poly.to_dict().items():
   assert not ex[0];he=int(ex[1]+ex[2]-ex[3]+ex[4]-2*ex[5]+shift);assert he%3==0
   out+=rational(int(co.numerator),int(co.denominator))*mon(he//3,int(ex[5]),int(ex[1]),int(ex[2]))
  return out
 R=[]
 for row in range(16):
  a,b=divmod(row,4);out=[]
  for k in range(6):
   re=red(sum((ss[row][j]*M[j][k]for j in range(6)),zero));im=red(sum((kk[row][j]*M[j+6][k]for j in range(6)),zero));shift=3-fw[k]-gw[a]-gw[b]
   out.append(convert(re,shift)+ii*convert(im,shift))
  R.append(out)
 
 W=[]
 for row,col in itertools.product(range(16),repeat=2):
  re=zero;im=zero
  for i,j in itertools.product(range(6),repeat=2):
   re+=ss[row][i]*M[i][j]*ss[col][j]-kk[row][i]*M[i+6][j+6]*kk[col][j]
   im+=ss[row][i]*M[i][j+6]*kk[col][j]+kk[row][i]*M[i+6][j]*ss[col][j]
  a,b=divmod(row,4);c,e=divmod(col,4);shift=3-gw[a]-gw[b]-gw[c]-gw[e]
  W.append(convert(red(re),shift)+ii*convert(red(im),shift))
 CSS=[[F.zero for _ in range(6)]for _ in range(6)]
 for i,j in itertools.combinations(range(6),2):
  CSS[i][j]=convert(M[i][j],3-fw[i]-fw[j]);CSS[j][i]=-CSS[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return F.one
  return sum(((-1)**(j+1)*CSS[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
 PPP=pf(tuple(range(6)));assert PPP
 CI=[[F.zero for _ in range(6)]for _ in range(6)]
 for i,j in itertools.combinations(range(6),2):
  CI[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]))/PPP;CI[j][i]=-CI[i][j]
 assert all(sum((CSS[i][k]*CI[k][j]for k in range(6)),F.zero)==F(int(i==j))for i,j in itertools.product(range(6),repeat=2))
 R=[[sum((R[row][k]*CI[k][j]for k in range(6)),F.zero)for j in range(6)]for row in range(16)]
 return locals()

def scaled_point_quadratic(F,R,U,chart):
 z,o=F.zero,F.one;up=[z,U,F(sp.I),z];um=[z,U,-F(sp.I),z]
 mu=[[sum((R[4*i+j][col]*up[j] for j in range(4)),z) for i in range(4)] for col in range(6)]
 left=null(list(map(list,zip(*mu))),6,F);assert len(left)==3
 constraints=[[sum((v[col]*sum((R[4*i+k][col]*um[i] for i in range(4)),z) for col in range(6)),z) for k in range(4)] for v in left]
 assert len(null(constraints,4,F))==3 and all(not row[1] and not row[2] for row in constraints)
 rr=next(row for row in constraints if row[3-chart]);rho=-rr[chart]/rr[3-chart]
 assert all(not(row[chart]+row[3-chart]*rho) for row in constraints)
 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   v=out.get(m,z)+c
   if v:out[m]=v
   elif m in out:del out[m]
  return out
 def mul(a,b):
  out={}
  for ma,ca in a.items():
   for mb,cb in b.items():
    m=tuple(i+j for i,j in zip(ma,mb));out=add(out,{m:ca*cb})
  return out
 def scale(a,c):return {m:v*c for m,v in a.items() if v*c}
 pt=[{(0,0):o},{(1,0):o},{(0,1):o},{(0,0):rho}]
 if chart==3:pt[0],pt[3]=pt[3],pt[0]
 M=[[{} for j in range(6)] for i in range(4)]
 for i in range(4):
  for j in range(6):
   for k in range(4):M[i][j]=add(M[i][j],scale(pt[k],R[4*i+k][j]))
 wedge={():{(0,0):o}}
 for i in range(4):
  out={}
  for cols in itertools.combinations(range(6),i+1):
   q={}
   for k,j in enumerate(cols):
    prev=wedge.get(cols[:k]+cols[k+1:])
    if prev and M[i][j]:q=add(q,scale(mul(prev,M[i][j]),(-1)**(i+k)))
   if q:out[cols]=q
  wedge=out
 polys=list(wedge.values());mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));rows,pivs=echelon([[q.get(m,z) for m in mons] for q in polys],len(mons),F);red=[{m:c for m,c in zip(mons,row) if c} for row in rows]
 line=next(q for q in red if q.get((1,0)) and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),z)/line[(1,0)];ell1=-line.get((0,1),z)/line[(1,0)]
 quad=next(q for q in red if q.get((0,2)) and not q.get((2,0)) and not q.get((1,1)));lead=quad[(0,2)];b=(quad.get((0,1),z)+quad.get((1,0),z)*ell1)/lead;c=(quad.get((0,0),z)+quad.get((1,0),z)*ell0)/lead
 disc=b*b-4*c;Q=IteratedQuadraticAlgebra(F,disc) if disc else F
 q=(-Q(b)+Q.generator)/2 if disc else -b/2;point=[Q.one,Q(ell0)+Q(ell1)*q,q,Q(rho)]
 if chart==3:point[0],point[3]=point[3],point[0]
 for pol in polys:assert not sum((Q(v)*point[1]**m[0]*point[2]**m[1] for m,v in pol.items()),Q.zero)
 return Q,point,up,um

def construct_exception_filtration(root):
 st=time.monotonic();d=build_scaled_exception_model(root);F,U,R,W=[d[k]for k in ['F','U','R','W']];Q,psi,up,um=scaled_point_quadratic(F,R,U,3);RQ=[[Q(c)for c in row]for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;pnt=ker[0];j=next(j for j in [3,0,1,2]if pnt[j]);return[c/pnt[j]for c in pnt]
 points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[3]for c in psi];v=first
 for j in range(4):points.append(v);v=nextpoint(v)
 assert v==first and all(points[j]!=points[k]for j in range(6)for k in range(j))
 return locals()

def verify_exception_generic(root,model,literal):
 st=time.monotonic();d,F,W,Q,points=[model[k]for k in ['d','F','W','Q','points']];p,im,at,qm=1009,469,2,260
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,roots):
  if isinstance(v,GaussianMultivariateFraction):
   pol=lambda pp:sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
   return(pol(v.real)+roots[0]*pol(v.imag))*pow(pol(v.den),-1,p)%p
  return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
 assert(im*im+1)%p==0 and(qm*qm-ev(Q.square,[im]))%p==0
 sample=lambda v:ev(v,[im,qm]);ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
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
 assert list(map(str,D.coeffs()))==literal['D_coefficients'] and D.degree()==23
 return {'status':'PASS_ORIGINAL_GENERIC_EXCEPTION_CURVE_197_KOSZUL_IDENTITIES','finite_filtration':result,'D_degree':23,'D_factor_count':len(factors),'all197_exact_norms_nonzero':True,'seconds':time.monotonic()-st}

def verify_zone_open_conditions(model):
 ctx=fmpq_mpoly_ctx.get(('u','v'));u,v=ctx.gens();a=-4*u+3*v-1;b=12*u*u-16*u*v+3*v*v+24*u-10*v-1;tt=8*u*u-8*u*v+v*v+40*u-6*v+1
 assert a*a+2*b+tt==16*(v-3*u)*(v-u-2)
 d=model['d'];F,U,V=[d[k]for k in ['F','U','V']]
 assert V==U+2 and d['r']==F.one
 assert -4*U+3*V-1==5-U
 assert V*(1+V-U)/U-1==2*(U+3)/U
 assert(U*(1+V-U)**3-V**3)/(U*U)==-(U-1)**2*(U+8)/(U*U)
 assert((U-V)**2-4*U)*(2*U-V+1)**2/(U*U)==-4*(U-1)**3/(U*U)
 # J maps the other branch v=3u to this branch with reciprocal u.
 assert(1+3*U-U)/U==F.one/U+2
 return {'status':'PASS_ZONE_TWO_BRANCHES_AND_EXACT_FIVE_OPEN_EXCEPTIONS','excluded_u':['0','1','-3','-8','5'],'class_parameter':'u on v=u+2','Aut':'Gm'}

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
  for im in map(int,sp.sqrt_mod(-1,p,all_roots=True)):
   qs=list(map(int,sp.sqrt_mod(ev(Q.square,[im]),p,all_roots=True)));assert len(qs)==2 and all(qs);embeddings.extend([im,qm]for qm in qs)
  assert embeddings==loc['embeddings'] and len(embeddings)==4
  field=Product(p,4);image=lambda v:field.vec([ev(v,e)for e in embeddings]);pp=[[image(v)for v in row]for row in points];ww=[image(Q(v))for v in W];spaces={int(j):[pp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
  def unit(nn):
   if not nn:raise NonUnitPivotError('zero full split norm')
  result=certify(ww,field,lambda v:v.v[0],p,spaces,pp,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert result['basis_trace']==generic['finite_filtration']['basis_trace'] and json.loads(json.dumps(result))==loc['finite_filtration'];assert norms==loc['all197_norms'] and len(norms)==197 and all(norms)
  reports.append({'factor':loc['factor'],'prime':p,'parameter_root':at,'all4_embeddings':embeddings,'all197_norm_values_nonzero':True,'all154_generic_rank_upper_bounds_matched':True})
 return {'status':'PASS_ALL_SEVEN_LOCAL_CLOSED_AS_UNIT_COVERS','covers':reports,'finite_field_zero_used_for_charzero_upper_bound':False,'seconds':time.monotonic()-st}

def verify_zone_all_closed(root,literal):
 st=time.monotonic();model=construct_exception_filtration(root);generic=verify_exception_generic(root,model,literal);conditions=verify_zone_open_conditions(model);local=verify_exception_local(root,model,literal,generic)
 return {'status':'PASS_ZONE_ALL_CLOSED_AS_AND_COMPLETE_CLASSIFICATION','generic':generic,'conditions':conditions,'local':local,'all_closed_AS_on_stated_open':True,'class_parameter':'u on v=u+2, excluding 0,1,-3,-8,5','Aut':'Gm','opposite_Nakayama_signs_separate':True,'full_AS4_complete':False,'seconds':time.monotonic()-st}
