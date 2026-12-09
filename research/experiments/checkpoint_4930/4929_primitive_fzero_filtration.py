"""Finite localized Koszul filtration for the resonant f=0 family."""
from pathlib import Path
import json,itertools,time
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import full_norm
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from apolar_finite_filtration_basis_trace import certify
def echelon(rows,ncols,F):
 a=[r[:] for r in rows];pivs=[];r=0
 for j in range(ncols):
  k=next((k for k in range(r,len(a)) if a[k][j]),None)
  if k is None:continue
  a[r],a[k]=a[k],a[r];iv=F.one/a[r][j];a[r]=[v*iv for v in a[r]]
  for k in range(len(a)):
   if k!=r and a[k][j]:
    co=a[k][j];a[k]=[u-co*v for u,v in zip(a[k],a[r])]
  pivs.append(j);r+=1
  if r==len(a):break
 assert all(not c for row in a[r:] for c in row)
 return a[:r],pivs

def null(rows,ncols,F):
 a,pivs=echelon(rows,ncols,F);out=[]
 for j in range(ncols):
  if j in pivs:continue
  v=[F.zero]*ncols;v[j]=F.one
  for row,k in zip(a,pivs):v[k]=-row[j]
  assert all(not sum((c*d for c,d in zip(row,v)),F.zero) for row in rows);out.append(v)
 return out

def point_quadratic(F,R,chart):
 z,o=F.zero,F.one;up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]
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
 disc=b*b-4*c;Q=NativeQuadraticFunctionField(F,disc) if disc else F
 q=(-Q(b)+Q.generator)/2 if disc else -b/2;point=[Q.one,Q(ell0)+Q(ell1)*q,q,Q(rho)]
 if chart==3:point[0],point[3]=point[3],point[0]
 for pol in polys:assert not sum((Q(v)*point[1]**m[0]*point[2]**m[1] for m,v in pol.items()),Q.zero)
 return Q,point,up,um

def verify_primitive_fzero(root):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);F=NativeQuadraticFunctionField(B,2);h=F(B(hs));r=F.generator;model=build_candidate(root,F,h,r);tensors=original_tensors(model,F)
 scale=(64+44*r)*h**6+4*h**3+20*r-28
 for tensor in tensors:
  tensor['tensor']=[scale*v for v in tensor['tensor']]
  tensor['relation_frame']=[[scale*v for v in row]for row in tensor['relation_frame']]
 model['V']=[scale*v for v in model['V']];model['P']=scale**3*model['P'];model['auxiliary_denominator']=F.one
 delta=3-2*r;cc=model['P']/(h**6*(h**3-delta)**2*(h**3-delta**2));assert cc
 for leaf in [cc.a,cc.b]:assert all(not any(ex)for pol in [leaf.real,leaf.imag,leaf.den]for ex in pol.monoms())
 print('PRIMITIVE_P_FACTOR_CONSTANT',cc,flush=True)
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
 return {'status':'PASS_PRIMITIVE_PROJECTIVE_FZERO_FINITE_KOSZUL_GENERIC_LOCALIZATION','chart':chart,'collapsed_auxiliary_quadratic':True,'embedding':[p,im,rm,at,qm],'four_distinct_two_periodic_points':True,'points':[[encode(v)for v in row]for row in points],'finite_filtration':result,'unit_norms':len(norms),'Gaussian_conjugation_transfers_all_original_tensor_and_relation_coefficients':True,'all_localization_factors':[list(k)for k in sorted(factors,key=lambda k:(len(k),k))],'factor_count':len(factors),'squarefree_D_degree':D.degree(),'D_coefficients':list(map(str,D.coeffs())),'exact_localization_covers_all_original_coordinate_tensor_point_denominators_and_all197_norm_numerators':True,'uniform_AS_conclusion_uses_written_localized_finite_filtration_argument':True,'excluded_closed_roots_classified':False,'seconds':time.monotonic()-st}

if __name__=="__main__":
 import sys
 report=verify_primitive_fzero(Path.cwd());Path("work/4929_primitive_fzero_filtration_verified.json").write_text(json.dumps(report,indent=2)+"\n");print(report["status"],report["factor_count"],report["squarefree_D_degree"],report["seconds"],flush=True)
