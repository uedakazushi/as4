from pathlib import Path
import json,itertools,sys,sympy as S,time
from flint import nmod_poly,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
import functools
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus125_over16_classification'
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
  prime=int(trial);imod=int(S.sqrt_mod(-1,prime,all_roots=True)[0]);hs=nmod_poly([1,0,0,4],prime).roots();found=False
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

import functools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();data=json.loads((ROOT/inp['family_input']).read_text());lin={'V':inp['homogeneous_V']};pc=fmpq_mpoly_ctx.get(('x','y','t'));h=S.Symbol('hh');alpha=S.real_root(S.Rational(-1,4),3);K=S.QQ.algebraic_field(S.I,alpha);a=K.from_sympy(alpha);ii=K.from_sympy(S.I);z=a**3;xx=K.one/a-a*a
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):
  if isinstance(v,type(K.one)):return v
  try:return K.convert(v)
  except Exception:return K.from_sympy(S.sympify(v))
BA=Adapter();models=[]
def evh(q):
 n,d=S.cancel(S.sympify(q,locals={'hh':h})).as_numer_denom()
 def ev(p):return sum((K.convert(c)*a**int(m[0])for m,c in S.Poly(p,h,domain=S.QQ).terms()),K.zero)
 de=ev(d);assert de;return ev(n)/de
for value in [S.Rational(-10,17),S.Integer(0)]:
 sv=K.convert(value);rv=K.one;gamma=-((2*z*z+11*z+K.convert(9))*sv*sv+2*(z+K.convert(3))*sv+K.one)/(a*(2*z+K.one));F=NativeQuadraticFunctionField(BA,gamma);fv=F.generator
 def lift(c):return NativeQuadraticFraction(F,c,K.zero)
 from sympy.polys.rings import ring
 PR,zz=ring('zz',K);fac=(zz**2-PR(gamma)).factor_list()[1];assert len(fac)==1 and fac[0][0].degree()==2
 V=[lift(evh(row[0])*sv+evh(row[2]))+lift(evh(row[1]))*fv for row in lin['V']];C=[[F.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=F.zero
  for p,v in zip(row,V):
   val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=lift(val)*v
  C[i][j]=co;C[j][i]=-co
 def rank(rows,ncols):
  M=[r[:]for r in rows];rr=0;piv=[]
  for col in range(ncols):
   choice=next((i for i in range(rr,len(M))if M[i][col].norm()),None)
   if choice is None:assert all(not M[i][col]for i in range(rr,len(M)));continue
   M[rr],M[choice]=M[choice],M[rr];iv=F.one/M[rr][col];M[rr]=[c*iv for c in M[rr]]
   for i in range(rr+1,len(M)):
    c=M[i][col]
    if c:M[i]=[u-c*v for u,v in zip(M[i],M[rr])]
   piv.append(col);rr+=1
   if rr==len(M):break
  return rr,piv
 cr,cols=rank(C,12);assert cr==6;sr,_=rank(C[:6],12)
 Z,O=F.zero,F.one;half=O/2;LL=[[Z]*12 for _ in range(16)];im=lift(ii)
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,lift(xx))]]):
  for row,c in terms:LL[row][col]=c
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
 RR=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in cols]for i in range(16)];sources=[]
 for k in range(6):
  for gen in range(4):
   row=[Z]*64;other=[Z]*64
   for ij in range(16):row[4*ij+gen]=RR[ij][k];other[16*gen+ij]=RR[ij][k]
   sources.extend([row,other])
 rank3,_=rank(sources,64);A3=64-rank3
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return O
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
 P=pf(tuple(range(6)));assert all(not pf(tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2))
 rec={'s':str(value),'C_rank':cr,'symmetric_projection_rank':sr,'relation_columns':cols,'A3':A3,'degree3_relation_rank':rank3,'P_unit':bool(P.norm()),'gamma_over_h2':str(K.to_sympy(gamma/(a*a))),'field_degree':int(K.mod.degree())};models.append(rec)
 if value==0:
  assert sr==6 and A3==20 and P.norm();assert gamma==8*a*a;assert V[9].norm()and 2*V[0]/V[9]==lift(a);analyze_model('s_zero_AS',F,V,C,K)
 else:assert sr==5 and A3==22 and not P and gamma==-K.convert(4)*a*a/K.convert(17)
 print('CLOSED_MINUS125OVER16_MODEL_PASS',rec,flush=True)
assert len(proofs)==1 and proofs[0]['unit_norm_count']==197
M=fmpq_poly([-16,0,0,-13,0,0,4]);hc=fmpq_mpoly_ctx.get(('h',));source=json.loads((ROOT/inp['h_open_certificate']).read_text());units=[]
for j,v in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(v,hc).to_dict();n=max(m[0]for m in dc);p=fmpq_poly([dc.get((k,),0)for k in range(n+1)]);g,u,_=p.xgcd(M);assert g==fmpq_poly([1]);res=p%M;iv=u%M;assert(res*iv)%M==fmpq_poly([1]);units.append({'source_index':j,'residue':[str(c)for c in res.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(units)==57 and M.gcd(M.derivative())==fmpq_poly([1]);zz=fmpq_poly([0,1]);assert 16*(1-zz)**3+125*zz==-(4*zz+1)*(4*zz**2-13*zz-16)
assert -4*S.Rational(-125,16)-27==S.Rational(17,4)
report={'status':'PASS_CLOSED_MINUS125OVER16_EXACTLY_TEN_AS_TWO_NONAS_FIVE_CLASSES','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'models':models,'koszul_filtrations':proofs,'other_h_unit_records':units,'AS_geometric_points':10,'non_AS_geometric_points':2,'graded_AS_classes':5,'all_AS_graded_automorphism_groups':'Gm','remaining_unclassified_q':[-27,4],'complete_nonzero_AS_invariant':'(q,h/x²,[s:r]), withh=2V0/V9onthenews=0branch','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
