from pathlib import Path
import json,itertools,sys,sympy as S,time
from flint import nmod_poly,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
import functools
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','seed_filtration_input','h_open_proof','h_open_certificate','prior_open_proof','prior_open_certificate','normalizer_proof']:
 assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
proofs=[]
def analyze_model(kind,F,V,C,K):
 Z,O=F.zero,F.one
 def lift(c):return NativeQuadraticFraction(F,c,K.zero)
 def norm(c):return c.norm()
 def rref(rows,ncols):
  M=[r[:]for r in rows];piv=[];rank=0
  for col in range(ncols):
   choice=next((i for i in range(rank,len(M))if norm(M[i][col])),None)
   if choice is None:
    assert all(not M[i][col]for i in range(rank,len(M))),'NoUnitPivot'
    continue
   M[rank],M[choice]=M[choice],M[rank];iv=O/M[rank][col];M[rank]=[c*iv for c in M[rank]]
   for i in range(len(M)):
    if i==rank:continue
    c=M[i][col]
    if c:M[i]=[u-c*v for u,v in zip(M[i],M[rank])]
   piv.append(col);rank+=1
   if rank==len(M):break
  assert all(not c for row in M[rank:]for c in row)
  return M,piv
 def kernel(rows,ncols):
  M,piv=rref(rows,ncols);out=[]
  for j in range(ncols):
   if j in piv:continue
   v=[Z]*ncols;v[j]=O
   for i,k in enumerate(piv):v[k]=-M[i][j]
   assert all(not sum((u*c for u,c in zip(row,v)),Z)for row in rows);out.append(v)
  return out
 half=O/2;LL=[[Z]*12 for _ in range(16)];ax=lift(xx);im=lift(ii)
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,ax)]]):
  for row,c in terms:LL[row][col]=c
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
 RR=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in range(6)]for i in range(16)]
 up=[Z,O,im,Z];um=[Z,O,-im,Z]
 def mp(v):return[[sum((RR[4*i+j][col]*v[j]for j in range(4)),Z)for i in range(4)]for col in range(6)]
 mu=mp(up);assert len(rref(mu,4)[1])==3;ann=kernel(list(map(list,zip(*mu))),6);assert len(ann)==3
 constraints=[[sum((v[col]*sum((RR[4*i+k][col]*um[i]for i in range(4)),Z)for col in range(6)),Z)for k in range(4)]for v in ann];M,piv=rref(constraints,4);assert len(piv)==1;n=M[0];assert not n[1]and not n[2]
 if n[3]:rho=-n[0]/n[3];point=[{(0,0):O},{(1,0):O},{(0,1):O},{(0,0):rho}];chart='a1'
 else:assert n[0];rho=None;point=[{},{(1,0):O},{(0,1):O},{(0,0):O}];chart='a0_d1'
 print('A9_CLOSED_NIL_COLON_PLANE',kind,chart,time.monotonic()-st,flush=True)
 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   v=out.get(m,Z)+c
   if v:out[m]=v
   elif m in out:del out[m]
  return out
 def mul(a,b):
  out={}
  for ma,ca in a.items():
   for mb,cb in b.items():
    m=(ma[0]+mb[0],ma[1]+mb[1]);v=out.get(m,Z)+ca*cb
    if v:out[m]=v
    elif m in out:del out[m]
  return out
 def scale(a,c):return{m:v*c for m,v in a.items()if v*c}
 B=[[{}for j in range(6)]for i in range(4)]
 for i in range(4):
  for j in range(6):
   for l in range(4):B[i][j]=add(B[i][j],scale(point[l],RR[4*i+l][j]))
 wedge={():{(0,0):O}}
 for i in range(4):
  out={}
  for cc in itertools.combinations(range(6),i+1):
   p={}
   for k,j in enumerate(cc):
    if wedge.get(cc[:k]+cc[k+1:])and B[i][j]:p=add(p,scale(mul(wedge[cc[:k]+cc[k+1:]],B[i][j]),F(-1 if(i+k)%2 else 1)))
   if p:out[cc]=p
  wedge=out
 polys=list(wedge.values());mons=sorted({m for p in polys for m in p},key=lambda m:(-sum(m),-m[0],-m[1]));E,piv=rref([[p.get(m,Z)for m in mons]for p in polys],len(mons));basis=[{m:c for m,c in zip(mons,row)if c}for row in E if any(row)];print('A9_POINT_MINOR_ROWSPACE',kind,len(piv),time.monotonic()-st,flush=True)
 line=next(p for p in basis if all(sum(m)<=1 for m in p)and(p.get((1,0))or p.get((0,1))));swapped=False
 if not line.get((1,0)):
  polys=[{(b,a):c for(a,b),c in p.items()}for p in polys];line={(b,a):c for(a,b),c in line.items()};swapped=True
 ell0=-line.get((0,0),Z)/line[(1,0)];ell1=-line.get((0,1),Z)/line[(1,0)]
 def clean(p):return{j:c for j,c in p.items()if c}
 def rem(p,q):
  p=clean(dict(p));q=clean(q);d=max(q)
  while p and max(p)>=d:
   j=max(p);c=p[j]/q[d];shift=j-d
   for k,v in q.items():p[k+shift]=p.get(k+shift,Z)-c*v
   p=clean(p)
  return p
 def gcd(p,q):
  while q:p,q=q,rem(p,q)
  return{j:c/p[max(p)]for j,c in p.items()}if p else{}
 G={}
 for p in polys:
  q={}
  for(a,b),c in p.items():
   for u in range(a+1):q[b+u]=q.get(b+u,Z)+c*F(S.binomial(a,u))*ell0**(a-u)*ell1**u
  q=clean(q)
  if q:G=q if not G else gcd(G,q)
 assert len(piv)==11;assert max(G)==2;G={j:c/G[2]for j,c in G.items()};bq,cq=G.get(1,Z),G.get(0,Z);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
 def lq(c):return NativeQuadraticFraction(Q,c,Z)
 qq=(-lq(bq)+Q.generator)/2;bb=lq(ell0)+lq(ell1)*qq;cc=qq
 if swapped:bb,cc=cc,bb
 psi=[Q.one,bb,cc,lq(rho)]if chart=='a1'else[Q.zero,bb,cc,Q.one]
 for p in polys:
  # polys were swapped only for elimination; restore the original b/c coordinates for direct zero tests.
  bval,cval=(psi[2],psi[1])if swapped else(psi[1],psi[2]);assert not sum((lq(c)*bval**m[0]*cval**m[1]for m,c in p.items()),Q.zero)
 assert S.expand(K.ext.as_expr()-alpha-S.I)==0
 for trial in S.primerange(1009,30000):
  if trial%4!=1:continue
  prime=int(trial);imod=int(S.sqrt_mod(-1,prime,all_roots=True)[0]);hs=nmod_poly([9,0,0,36,0,0,36,0,0,8],prime).roots();found=False
  for hhmod,mult in hs:
   hm=int(hhmod);theta_mod=(hm+imod)%prime
   def sampleK(c):
    out=0
    for v in c.to_list():out=(out*theta_mod+int(v.numerator)*pow(int(v.denominator)%prime,-1,prime))%prime
    return out
   try:fs=S.sqrt_mod(sampleK(F.square),prime,all_roots=True)
   except ValueError:continue
   for fvmod in fs:
    fm=int(fvmod)
    def sampleF(c):return(sampleK(c.a)+fm*sampleK(c.b))%prime
    try:qs=S.sqrt_mod(sampleF(Q.square),prime,all_roots=True)
    except ValueError:continue
    if qs:qm=int(qs[0]);found=True;break
   if found:break
  if found:break
 assert found
 def sample(c):return(sampleF(c.a)+qm*sampleF(c.b))%prime
 def absolute(c):return c.norm().norm()
 def normalize(v):
  for c in v:
   if absolute(c):return[w/c for w in v]
  for m in range(13):
   c=sum((Q(m**j)*w for j,w in enumerate(v)),Q.zero)
   if absolute(c):return[w/c for w in v]
  return None
 psi=normalize(psi);assert psi is not None;RQ=[[lq(c)for c in row]for row in RR]
 def nextpoint(p,number):
  MM=[[sum((RQ[4*i+j][k]*p[j]for j in range(4)),Q.zero)for k in range(6)]for i in range(4)];_,rank=nmod_mat([[sample(c)for c in row]for row in MM],prime).rref();assert rank==3
  for cols in itertools.combinations(range(6),3):
   out=[]
   for deleted in range(4):
    rows=[j for j in range(4)if j!=deleted];v=Q.zero
    for pm in itertools.permutations(range(3)):
     c=Q((-1)**(deleted+sum(pm[a]>pm[b]for a in range(3)for b in range(a+1,3))))
     for a,b in enumerate(pm):c*=MM[rows[a]][cols[b]]
     v+=c
    out.append(v)
   out=normalize(out)
   if out is not None:
    assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));return out
  raise AssertionError('No unit cofactors')
 cycle=[psi]
 for j in range(3):cycle.append(nextpoint(cycle[-1],j))
 assert nextpoint(cycle[-1],3)==psi;print('A9_EXACT_POINT_FOUR_CYCLE',kind,time.monotonic()-st,flush=True)
 points=[[lq(c)for c in up],[lq(c)for c in um]]+cycle;ref=json.loads((ROOT/inp['seed_filtration_input']).read_text());subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()};FC=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];WW=[[sum((FC[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)];wd=[lq(c)for row in WW for c in row]
 CM=[[NativeQuadraticFraction(F,c.a,-c.b)for c in row]for row in C];FM=[[sum((LL[i][j]*CM[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];WM=[[sum((FM[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)];sg=[1,-1,1,-1];ws=[sg[i]*sg[j]for i in range(4)for j in range(4)];assert all(WM[i][j]==-ws[i]*ws[j]*WW[i][j]for i in range(16)for j in range(16))
 def unit(n):
  if not n.norm():raise NonUnitPivotError('A9 absolute norm zero')
 result=certify(wd,Q,sample,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==197;proofs.append({'kind':kind,'field_minpoly':[str(c)for c in K.mod.to_list()],'minor_span_rank':len(piv),'point_chart':chart,'ell0':str(ell0),'ell1':str(ell1),'point_quadric':{str(j):str(c)for j,c in G.items()},'actual_pivot_norms':[str(n)for n in norms],'exact_sign_covariance_components':256,'unit_norm_count':len(norms),'filtration':result,'seconds':time.monotonic()-st});print('PASS_PROJECTIVE_A9_FINITE_KOSZUL_FILTRATION',kind,time.monotonic()-st,flush=True)
st=time.monotonic();h=S.Symbol('hh');A9=8*h**9+36*h**6+36*h**3+9;alpha=S.CRootOf(A9,0);K=S.QQ.algebraic_field(S.I,alpha);assert S.Poly(A9,h).is_irreducible;a=K.from_sympy(alpha);ii=K.from_sympy(S.I);z=a**3;xx=K.one/a-a*a
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):
  if isinstance(v,type(K.one)):return v
  try:return K.convert(v)
  except Exception:return K.from_sympy(S.sympify(v))
BA=Adapter();data=json.loads((ROOT/inp['family_input']).read_text());lin={'V':inp['homogeneous_V']};pc=fmpq_mpoly_ctx.get(('x','y','t'));records=[]
def evh(q):
 n,d=S.cancel(S.sympify(q,locals={'hh':h})).as_numer_denom()
 def ev(p):return sum((K.convert(c)*a**int(m[0])for m,c in S.Poly(p,h,domain=S.QQ).terms()),K.zero)
 de=ev(d);assert de;return ev(n)/de
for kind in['finite','infinity']:
 sv=-(4*z+K.one)/(2*(6*z*z+11*z+K.convert(3)))if kind=='finite'else K.one;rv=K.one if kind=='finite'else K.zero
 gamma=-((2*z*z+11*z+K.convert(9))*sv*sv+2*(z+K.convert(3))*sv*rv+rv*rv)/(a*(2*z+K.one));F=NativeQuadraticFunctionField(BA,gamma);fv=F.generator
 assert gamma
 from sympy.polys.rings import ring
 PR,zz=ring('zz',K);factors=(zz**2-PR(gamma)).factor_list()[1];assert len(factors)==1 and factors[0][0].degree()==2 and factors[0][1]==1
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
 rec={'kind':kind,'V11':int(kind=='finite'),'principal_Pf_norm_nonzero':bool(P.norm()),'all15_border_Pf_zero':True,'field_degree':int(K.mod.degree()),'seconds':time.monotonic()-st};records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True);analyze_model(kind,F,V,C,K)

assert len(proofs)==2
from flint import fmpq_poly
QH=fmpq_poly([0,1]);AA=8*QH**9+36*QH**6+36*QH**3+9;phi=[704969,224784,21744,576]
T=sum((fmpq_poly([c])*QH**(9-3*j)*(1-QH**3)**(3*j)for j,c in enumerate(phi)),fmpq_poly([]));M,rr=divmod(T,AA);assert not rr and M.degree()==18 and M.gcd(M.derivative())==fmpq_poly([1])
hc=fmpq_mpoly_ctx.get(('h',));source=json.loads((ROOT/inp['h_open_certificate']).read_text());units=[]
for j,v in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(v,hc).to_dict();n=max(m[0]for m in dc);p=fmpq_poly([dc.get((k,),0)for k in range(n+1)]);g,u,_=p.xgcd(M);assert g==fmpq_poly([1]);res=p%M;iv=u%M;assert(res*iv)%M==fmpq_poly([1]);units.append({'source_index':j,'residue':[str(c)for c in res.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(units)==57
# Independently derive homogeneous coordinates and conics from the pinned original family.
hh,vs,vf,vr=S.symbols('hh v4 v5 rr');yy,tt=S.symbols('y t');xa=1/hh-hh*hh
sub={S.Symbol('hh'):hh,S.Symbol('v4'):vs,S.Symbol('v5'):vf,S.Symbol('x'):xa,yy:0,tt:0}
dn=S.cancel(S.sympify(data['auxiliary_denominator']).subs(sub));u,g,j=[S.cancel(S.sympify(q).subs(sub)/dn)for q in data['auxiliary_numerators']]
va=[S.Integer(0)]*12;va[4]=vs;va[5]=vf;va[7]=g;va[9]=j;va[1]=2*hh*(-2*hh*vs+u);va[3]=-2*hh*vs-2*u;va[6]=-u;va[8]=hh*u;va[11]=1
for jj,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
 cs=[S.sympify(q).subs({S.Symbol('x'):xa,yy:0,tt:0})for q in row];va[jj]=S.cancel(-sum(cs[k]*va[k]for k in range(12)if k!=jj)/cs[jj])
for v,row in zip(va,inp['homogeneous_V']):
 pp=S.Poly(v,vs,vf,domain=S.QQ.frac_field(hh));assert pp.total_degree()<=1
 assert all(S.cancel(pp.coeff_monomial(m)-S.sympify(c))==0 for m,c in zip([vs,vf,1],row))
expected=[(2*hh**6+11*hh**3+9)*vs**2+2*(hh**3+3)*vs*vr+vr**2+hh*(2*hh**3+1)*vf**2,hh**2*((10*hh**3+11)*vs**2+4*(1-hh**3)*vs*vr)+(2*hh**3+1)*(4*hh**3+1)*vf**2]
for raw,ex,scale in zip(data['quadrics'],expected,[hh**2/2,hh]):
 pp=S.Poly(S.sympify(raw).subs({yy:0,tt:0}),vs,vf);hom=sum(co*vs**m[0]*vf**m[1]*vr**(2-sum(m))for m,co in pp.terms());assert S.expand(hom-scale*ex)==0

# The x image has degree nine, so each of the nine critical x has exactly one A9 root.
minx=S.Poly(S.minpoly(K.to_sympy(xx),S.Symbol('X')),S.Symbol('X'));assert minx.degree()==9
assert S.rem(minx,S.Poly(sum(c*S.Symbol('X')**(3*j)for j,c in enumerate(phi)),S.Symbol('X'))).is_zero
for expr in [6*h**6+11*h**3+3,4*h**3+1,2*h**3+1,2*h**6+11*h**3+9,h,1-h**3]:assert S.gcd(S.Poly(expr,h),S.Poly(A9,h)).degree()==0
assert S.gcd(S.Poly(A9,h),S.Poly(-4*(1-h**3)**3-27*h**3,h)).degree()==0
# h recovery is homogeneous; the two conics split in r(2Bs+Cr) at A9=0.
ss,rr,ff=S.symbols('s r f');zz=h**3
q1=(2*zz**2+11*zz+9)*ss**2+2*(zz+3)*ss*rr+rr**2+h*(2*zz+1)*ff**2
q2=h**2*((10*zz+11)*ss**2+4*(1-zz)*ss*rr)+(2*zz+1)*(4*zz+1)*ff**2
assert S.expand((2*zz+1)*(4*zz+1)*q1-h*(2*zz+1)*q2-(2*zz+1)*(A9*ss**2+2*(6*zz**2+11*zz+3)*ss*rr+(4*zz+1)*rr**2))==0
VV=[sum(S.sympify(c,locals={'hh':h})*v for c,v in zip(row,[ss,ff,rr]))for row in inp['homogeneous_V']]
assert S.cancel(VV[3]-2*VV[6]+2*h*VV[4])==0
prior=json.loads((ROOT/inp['prior_open_certificate']).read_text());remaining=[f for f in prior['remaining_q_factors']if f!=phi];assert len(remaining)==2 and sum(len(f)-1 for f in remaining)==2
report={'status':'PASS_PROJECTIVE_A9_BOUNDARY_TWELVE_AS_SIX_CLASSES_AND_DEGREE2_OPEN','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'models':records,'closed_koszul_filtrations':proofs,'other_h_polynomial':[str(c)for c in M.coeffs()],'other_h_unit_records':units,'affine_geometric_point_count_at_Phi3':10,'projective_geometric_point_count_at_Phi3':12,'affine_class_count_at_Phi3':5,'projective_class_count_at_Phi3':6,'remaining_q_factors':remaining,'invariant_exclusion_degree':2,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
