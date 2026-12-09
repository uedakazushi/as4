"""All closed AS values on the Szero K-family, using exact generic ranks and positive local norm minors.

No finite-field zero is used for a characteristic-zero rank upper bound.
The local proof uses irreducibility and all eight split embeddings.
"""
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
from first_I_resonant_fzero_uniform_Koszul import echelon,null
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from exact_gaussian_multivariate_function import NativeQuadraticFraction,GaussianMultivariateFraction
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product

def K_point_quadratic(F,R,chart):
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
 disc=b*b-4*c;Q=IteratedQuadraticAlgebra(F,disc) if disc else F
 q=(-Q(b)+Q.generator)/2 if disc else -b/2;point=[Q.one,Q(ell0)+Q(ell1)*q,q,Q(rho)]
 if chart==3:point[0],point[3]=point[3],point[0]
 for pol in polys:assert not sum((Q(v)*point[1]**m[0]*point[2]**m[1] for m,v in pol.items()),Q.zero)
 return Q,point,up,um

def construct_K_filtration(root):
 st=time.monotonic()
 d=build_Szero_K_tensors(root);F=d['F'];R=d['R'];W=d['W'];Q,psi,up,um=K_point_quadratic(F,R,0);chart=0
 RQ=[[Q(c)for c in row]for row in R]
 def nextpoint(v):
  M=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(M,4,Q);assert len(ker)==1;v=ker[0];j=next(j for j in [0,3,1,2]if v[j]);return[c/v[j]for c in v]
 points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[0]for c in psi];v=first
 for j in range(4):points.append(v);v=nextpoint(v)
 assert v==first
 assert all(nextpoint([Q(c)for c in pnt])==[Q(c)for c in pnt]for pnt in [up,um])
 p=1009;im=int(S.sqrt_mod(-1,p,all_roots=True)[0]);rm=int(S.sqrt_mod(2,p,all_roots=True)[0])
 def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def leaf(v,at):return(scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
 def base(v,at):return(leaf(v.a,at)+rm*leaf(v.b,at))%p
 for at in range(2,40):
  try:
   qs=S.sqrt_mod(base(Q.square,at),p,all_roots=True)
   if not qs:continue
   qm=int(qs[0]);sample=lambda v:(base(v.a,at)+qm*base(v.b,at))%p
   assert all(any(sample(c)for c in row)for row in points)
   if len({tuple(sample(c)for c in row)for row in points})<6:continue
   break
  except (ZeroDivisionError,ValueError,AssertionError):continue
 else:raise AssertionError('NO_SAMPLE')
 
 return locals()

def verify_K_generic_all_closed_open(root,model,literal):
 st=time.monotonic();d,F,R,W,Q,points,sample,p=[model[k]for k in ['d','F','R','W','Q','points','sample','p']]
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 result=certify([Q(v)for v in W],Q,sample,p,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
 def encode(v):
  if isinstance(v,GaussianMultivariateFraction):return{'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
  return[encode(v.a),encode(v.b)]
 polys={}
 def put(p):
  assert p;polys[str(p)]=p
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(v.den)
  else:walk(v.a);walk(v.b)
 for v in d['V']+W+[v for row in points for v in row]+[Q.square]:walk(v)
 def point_den(v):
  if isinstance(v,GaussianMultivariateFraction):assert len(v.den.monoms())==1
  else:point_den(v.a);point_den(v.b)
 for row in points:
  for v in row:point_den(v)
 for v in norms+[Q.square]:
  nn=full_norm(v);assert nn;walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
 factors={}
 for pol in polys.values():
  dd=pol.to_dict();degree=max(ex[0]for ex in dd);pp=fmpq_poly([dd.get((j,),0)for j in range(degree+1)])
  for fac,mul in pp.factor()[1]:
   if fac.degree()>0:fac=fac/fac.leading_coefficient();factors[tuple(map(str,fac.coeffs()))]=fac
 D=fmpq_poly([1])
 for key in sorted(factors,key=lambda k:(len(k),k)):D*=factors[key]
 assert [list(k)for k in sorted(factors,key=lambda k:(len(k),k))]==literal['all_denominator_and_norm_factors']
 assert list(map(str,D.coeffs()))==literal['D_coefficients'] and D.degree()==139 and len(factors)==17
 assert json.loads(json.dumps(result))==literal['finite_filtration'] and len(norms)==197
 assert [[encode(v)for v in row]for row in points]==literal['points'] and encode(Q.square)==literal['point_extension_square']
 assert Q.square==(F(16)/3+4*d['r'])*(d['h']**6-1)/d['h']**4
 assert (d['x']*d['x']*d['y']*d['y']-4*d['x']**3-4*d['y']**3+18*d['x']*d['y']-27)==4*(d['u']+1)**2*(d['u']**2-34*d['u']+1)/(81*d['u']**2)
 assert not any(D[j]for j in range(D.degree()+1)if j%3!=1)
 E=fmpq_poly([D[3*j+1]for j in range(47)]);rev=fmpq_poly(list(reversed(E.coeffs())));common=E.gcd(rev);common=common/common.leading_coefficient();U=fmpq_poly([0,1]);q=U**4+8*U**3+24*U**2-8*U+2;qr=fmpq_poly(list(reversed(q.coeffs())));expected=(U*U-1)*(U*U-34*U+1)*q*qr;expected/=expected.leading_coefficient();assert common==expected
 return {'status':'PASS_FRESH_K_197_GENERIC_KOSZUL_IDENTITIES_AND_FULL_LOCALIZATION','degree':139,'factor_count':17,'finite_filtration':result,'all197_exact_nonzero_norms':True,'coefficient_D':list(map(str,D.coeffs())),'reflection_common_u_factors':[[list(map(str,g.coeffs())),n]for g,n in common.factor()[1]],'all_original_denominators_and_norm_numerators_included':True,'discriminant_identity':True,'seconds':time.monotonic()-st}

def verify_K_quartic_local_unit_cover(root,model,literal,generic):
 st=time.monotonic();W,Q,points=[model[k]for k in ['W','Q','points']]
 g=fmpq_poly([fmpq(c)for c in literal['parameter_factor_h']]);expected=fmpq_poly([2,0,0,-8,0,0,24,0,0,8,0,0,1]);assert g==expected
 assert g.gcd(fmpq_poly([0,1])*(fmpq_poly([0,1])**6-1)).degree()==0
 factors=g.factor()[1];assert len(factors)==1 and factors[0][0]==g and factors[0][1]==1 and g.degree()==12
 p=int(literal['prime']);h=int(literal['h_root']);assert S.isprime(p) and p%24==1 and sum(int(c.numerator)*pow(int(c.denominator),-1,p)*pow(h,j,p)for j,c in enumerate(g.coeffs()))%p==0
 def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,roots):
  if isinstance(v,GaussianMultivariateFraction):
   pol=lambda q:sum(scalar(c)*pow(h,int(ex[0]),p)for ex,c in q.to_dict().items())%p
   return(pol(v.real)+roots[0]*pol(v.imag))*pow(pol(v.den),-1,p)%p
  return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
 embeddings=[]
 for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
  for r in map(int,S.sqrt_mod(2,p,all_roots=True)):
   qq=list(map(int,S.sqrt_mod(ev(Q.square,[im,r]),p,all_roots=True)));assert len(qq)==2 and all(qq)
   for q in qq:embeddings.append([im,r,q])
 assert embeddings==literal['all_split_embeddings'] and len(embeddings)==8
 # The coefficient and point coordinate denominators are evaluated at every embedding.
 for v in model['d']['V']+W:
  for e in embeddings:ev(Q(v),e)
 for row in points:
  for v in row:
   for e in embeddings:ev(v,e)
 field=Product(p,8);image=lambda v:field.vec([ev(v,e)for e in embeddings]);pp=[[image(v)for v in row]for row in points]
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[pp[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 def unit(nn):
  if not nn:raise NonUnitPivotError('full norm vanishes in the split quartic fiber')
 result=certify([image(Q(v))for v in W],field,lambda v:v.v[0],p,spaces,pp,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms')
 assert result['basis_trace']==generic['finite_filtration']['basis_trace'] and len(result['basis_trace'])==154
 assert json.loads(json.dumps(result))==literal['finite_filtration'] and norms==literal['full_norm_unit_values'] and len(norms)==197 and all(norms)
 return {'status':'PASS_FRESH_COMPLETE_QUARTIC_LOCAL_UNIT_MINOR_COVER','irreducible_h_factor':list(map(str,g.coeffs())),'prime':p,'h_root':h,'all8_embeddings':embeddings,'all197_full_norm_values_nonzero':norms,'all154_generic_rank_upper_bounds_matched':True,'charzero_local_conclusion_uses_written_Cramer_induction':True,'finite_field_zero_used_for_charzero_upper_bound':False,'seconds':time.monotonic()-st}
