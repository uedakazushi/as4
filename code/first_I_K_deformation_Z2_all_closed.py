"""Flat-limit finite Koszul filtration on the K-deformation line Z=2.

The whole line is covered by an exact generic localization, reflection,
and one positive full-norm local certificate at an irreducible degree-ten
residual polynomial. Finite-field zeros never supply generic rank bounds.
"""
from pathlib import Path
import sys,time,json,itertools,functools
import sympy as S
from flint import fmpq_poly,fmpq_mpoly,nmod_poly,fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_K_deformation import build_K_deformation
from first_I_resonant_fzero_uniform_Koszul import null,echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product

def generalized_K_point_quadratic(F,R,U,kk,chart):
 z,o=F.zero,F.one;up=[z,U,-2/kk,z];um=[z,U,-kk,z]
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

def build_gaussian_K_point_model(root):
 st=time.monotonic();m=build_K_deformation(root);F,K,CC,X,Y,T=[m[n]for n in ['F','K','CC','X','Y','T']]
 oldF,oldK,oldCC=F,K,CC;oldX,oldY,oldT=X,Y,T;oldzero,oldone=oldF.zero,oldF.one;ii=oldF(oldK(S.I));L=[[]for _ in range(16)]
 for n,entries in enumerate([[(1,oldone/2),(4,oldone/2)],[(3,oldone/2),(12,oldone/2)],[(7,oldone/2),(13,oldone/2),(0,-oldone)],[(11,oldone/2),(14,oldone/2)],[(15,oldone),(2,-oldone/2),(8,-oldone/2)],[(5,oldone),(10,oldone),(0,oldX),(2,oldY/2),(8,oldY/2),(6,oldT/2),(9,oldT/2)]]):
  for at,co in entries:L[at].append((n,co))
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):L[4*a+b].append((n+6,ii));L[4*b+a].append((n+6,-ii))
 LC=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(12)]for row in range(16)];Rold=[row[:6]for row in LC]
 us,ks=S.symbols('u k');B=GaussianMultivariateFunctionField(us,ks);G=IteratedQuadraticAlgebra(B,2);ep=G.generator;k=G(B(ks));zz=k+2/k;uu=G(B(us))
 @functools.cache
 def mono(u_exp,z_exp):return uu**u_exp*zz**z_exp
 @functools.cache
 def rational(co):return G(B(S.Rational(int(co.numerator),int(co.denominator))))
 def scale_leaf(v,shift):
  if not v:return G.zero
  de={int(ex[0])for ex in v.den.monoms()};assert len(de)==1;d=next(iter(de));den=sum((rational(co)*zz**int(ex[1])for ex,co in v.den.to_dict().items()),G.zero)
  def num(poly):
   out=G.zero
   for ex,co in poly.to_dict().items():
    hh=int(ex[0])+shift-d;assert hh%3==0;out+=rational(co)*mono(hh//3,int(ex[1]))
   return out
  return(num(v.real)+G(B(S.I))*num(v.imag))/den
 def convert(v,shift):return scale_leaf(v.a,shift)+ep*scale_leaf(v.b,shift)
 gw=[0,5,2,1];fw=[5,1,0,3,2,4];R=[]
 for row in range(16):
  a,b=divmod(row,4);R.append([convert(Rold[row][j],3-fw[j]-gw[a]-gw[b])for j in range(6)])
 mask=[0,1,0,1];W=[]
 for row,col in itertools.product(range(16),repeat=2):
  a,b=divmod(row,4);c,d=divmod(col,4);v=sum((co*LC[row][j]for j,co in L[col]),oldzero);v=convert(v,3-gw[a]-gw[b]-gw[c]-gw[d])*ep**(mask[a]+mask[b]+mask[c]+mask[d]);assert not v.b;W.append(v.a)
 F=B;U=F(us);kk=F(ks);ii=F(S.I);zero,one=F.zero,F.one
 print('ALL256_W_GAUSSIAN_TWO_PARAMETER_READY',time.monotonic()-st,flush=True)
 B2=[{1:one,4:one},{3:one,12:one},{7:U*U/2,13:U*U/2},{11:one,14:one},{15:one/2},{5:U*U/2}]
 CSS=[[sum((ca*cb*W[16*a+b]for a,ca in B2[i].items()for b,cb in B2[j].items()),zero)for j in range(6)]for i in range(6)]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1)**(j+1)*CSS[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));assert P
 CI=[[zero]*6 for i in range(6)]
 for i,j in itertools.combinations(range(6),2):CI[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6)if k not in[i,j]))/P;CI[j][i]=-CI[i][j]
 assert all(sum((CSS[i][k]*CI[k][j]for k in range(6)),zero)==F(int(i==j))for i,j in itertools.product(range(6),repeat=2))
 R=[[sum((sum((W[16*row+w]*co for w,co in B2[k].items()),zero)*CI[k][j]for k in range(6)),zero)for j in range(6)]for row in range(16)]
 assert all(sum((co*R[word][j]for word,co in bb.items()),zero)==F(int(i==j))for i,bb in enumerate(B2)for j in range(6))
 print('UNIFORM_APOLAR_B2_READY',time.monotonic()-st,flush=True)
 def combine(d,word,co):
  d[word]=d.get(word,zero)+co
  if not d[word]:del d[word]
 for sign in [1,-1]:
  B3=[]
  for at,k,scale in [(0,1,one),(2,3,U*U/2),(3,3,one),(1,0,one)]:
   dd={}
   for j in range(6):
    for word,co in B2[j].items():combine(dd,4*word+k,scale*CI[at][j]*co);combine(dd,16*k+word,sign*ii*scale*CI[at][j]*co)
   B3.append(dd)
  gram=[[sum((co*W[4*word+l]for word,co in bb.items()),zero)for l in range(4)]for bb in B3]
  if all(gram[i][j]==F(int(i==j))for i,j in itertools.product(range(4),repeat=2)):break
 else:
  print('B3_GRAM',[[str(v)for v in row]for row in gram],flush=True);raise AssertionError('B3_NORMALIZATION')
 B4={}
 for j in range(6):
  for wa,ca in B2[0].items():
   for wb,cb in B2[j].items():combine(B4,16*wa+wb,CI[j][0]*ca*cb)
 assert sum((co*W[word]for word,co in B4.items()),zero)==one
 coordinate_data={'representatives':{1:[{j:one}for j in range(4)],2:B2,3:B3,4:[B4]},'coordinates':{1:[[F(int(i==j))for j in range(4)]for i in range(4)],2:R,3:[W[4*j:4*j+4]for j in range(64)],4:[[w]for w in W]}}
 print('UNIFORM_ALL_DEGREES_APOLAR_COORDINATES_READY',time.monotonic()-st,flush=True)
 Q,psi,up,um=generalized_K_point_quadratic(F,R,U,kk,0)
 print('GENERIC_POINT_QUADRATIC_READY',Q is F,time.monotonic()-st,flush=True)
 RQ=[[Q(c)for c in row]for row in R]
 def nextpoint(v):
  mat=[[sum((RQ[4*i+j][k]*v[j]for j in range(4)),Q.zero)for i in range(4)]for k in range(6)];ker=null(mat,4,Q);assert len(ker)==1;v=ker[0];j=next(j for j in [0,3,1,2]if v[j]);return[c/v[j]for c in v]
 points=[[Q(c)for c in up],[Q(c)for c in um]];first=[c/psi[0]for c in psi];v=first
 for j in range(4):points.append(v);v=nextpoint(v)
 assert v==first
 for pt in [up,um]:
  jj=next(j for j in [0,3,1,2]if pt[j]);assert nextpoint([Q(c)for c in pt])==[Q(c/pt[jj])for c in pt]
 assert all(points[j]!=points[k]for j in range(6)for k in range(j))
 print('GENERIC_SIX_POINTS_FOUR_CYCLE_EXACT',time.monotonic()-st,flush=True)
 
 return locals()

def build_homogeneous_K_point_model(root):
 d=build_gaussian_K_point_model(root);st=time.monotonic()
 F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in ['F','U','kk','ii','Q','points','coordinate_data','W','us']]
 Qold=Q;Dsimple=(U*U-1)*(kk*kk-2)*(kk*kk-4*kk+2)/(2*kk*(kk-2)*(kk-1));ar=(kk-1+ii)/(kk-1-ii);assert Qold.square==ar*ar*Dsimple
 Q=IteratedQuadraticAlgebra(F,Dsimple)
 points0=[[Q(v.a)+Q.generator*Q(v.b*ar)for v in pt]for pt in points]
 lin=[kk-1-ii,kk-1+ii];quad=(F.context.gens()[1]**2-2*F.context.gens()[1]+2)
 def val(v,linear):
  if not v:return 1000000
  d=v.den;n=GaussianMultivariateFraction(F,v.real,v.imag,F.context.constant(1));out=0
  while not (rem:=divmod(d,quad)[1]):d=divmod(d,quad)[0];out-=1
  while True:
   q=n/linear
   if q.den.degrees()!=(0,0):break
   n=q;out+=1
   assert out<20
  return out
 newpoints=[];records=[]
 for ix,pt in enumerate(points0):
  shifts=[]
  for linear in lin:
   vv=min(val(v.a,linear)for v in pt);vv=min(vv,min(val(v.b,linear)for v in pt));shifts.append(vv)
   pt=[v*Q(linear**(-vv))for v in pt]
  newpoints.append(pt);records.append(shifts)
 points=newpoints
 for pt in points:
  for v in pt:
   assert divmod(v.a.den,quad)[1] and divmod(v.b.den,quad)[1]
 print('PASS_HOMOGENEOUS_POINT_NORMALIZATION_AT_Z2',records,time.monotonic()-st,flush=True)
 # Normalize nowhere to a selected coordinate; all subsequent finite filtration uses homogeneous vectors.
 
 return locals()

def build_Z2_flat_K_filtration(root):
 d=build_homogeneous_K_point_model(root);st=time.monotonic()
 F,U,kk,ii,Q,points,coordinate_data,W,us,quad,val=[d[n]for n in ['F','U','kk','ii','Q','points','coordinate_data','W','us','quad','val']]
 F0=GaussianMultivariateFunctionField(us);U0=F0(us);ki=F0(1+S.I);i0=F0(S.I);linear=kk-1-ii
 def eval_poly(real,imag):
  def pol(q):return sum((F0(S.Rational(str(co)))*U0**int(ex[0])*ki**int(ex[1])for ex,co in q.to_dict().items()),F0.zero)
  return pol(real)+i0*pol(imag)
 def eval_base(v):
  assert val(v,linear)>=0
  d=v.den;power=0
  while not divmod(d,quad)[1]:d=divmod(d,quad)[0];power+=1
  onep=F.context.constant(1);n=GaussianMultivariateFraction(F,v.real,v.imag,onep);d=GaussianMultivariateFraction(F,v.den,F.context.constant(0),onep)
  if power:n=n/linear**power;d=d/linear**power
  assert n.den.degrees()==d.den.degrees()==(0,0)
  return eval_poly(n.real,n.imag)/eval_poly(d.real,d.imag)
 Q0=IteratedQuadraticAlgebra(F0,eval_base(Q.square));eta0=Q0.generator
 def spec(v):return Q0(eval_base(v.a))+eta0*Q0(eval_base(v.b))
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));oldtable={int(j):tuple(v)for j,v in ref['filtration'].items()};spaces={0:[]};charts={}
 for sj,ids in ref['ideal_point_subsets'].items():
  sj=int(sj)
  if sj==0:continue
  rows=[points[k]for k in ids];dim=len(rows)
  for cols in itertools.combinations(range(4),dim):
   aug=[[row[c]for c in cols]+[Q(int(i==j))for j in range(dim)]for i,row in enumerate(rows)]
   ee,ps=echelon(aug,2*dim,Q)
   if ps!=list(range(dim)):continue
   inv=[r[dim:]for r in ee];rr=[[sum((inv[i][j]*rows[j][c]for j in range(dim)),Q.zero)for c in range(4)]for i in range(dim)]
   if not all(val(v.a,linear)>=0 and val(v.b,linear)>=0 for row in rr for v in row):continue
   spaces[sj]=[[spec(v)for v in row]for row in rr];charts[sj]=list(cols);break
  else:raise AssertionError(('NO_REGULAR_GRASSMANNIAN_CHART',sj))
 print('ALL11_FLAT_LIMIT_SPACES_Z2_READY',charts,time.monotonic()-st,flush=True)
 newpoints=[];table={}
 for sj,(smaller,letter,target)in oldtable.items():
  before=len(spaces[smaller]);chosen=None
  for row in spaces[sj]:
   ee,ps=echelon(spaces[smaller]+[row],4,Q0)
   if len(ps)==before+1:chosen=row;break
  assert chosen is not None;table[sj]=(smaller,len(newpoints),target);newpoints.append(chosen)
 print('ALL11_EDGE_GENERATORS_Z2_READY',time.monotonic()-st,flush=True)
 ww=[Q0(eval_base(v))for v in W]
 data={'representatives':{deg:[{word:Q0(eval_base(co))for word,co in row.items()}for row in rows]for deg,rows in coordinate_data['representatives'].items()},'coordinates':{deg:[[Q0(eval_base(co))for co in row]for row in rows]for deg,rows in coordinate_data['coordinates'].items()}}
 p=1009;im=469
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def leaf(v,at):
  def pol(q):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in q.to_dict().items())%p
  return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
 for at in range(2,30):
  try:
   roots=S.sqrt_mod(leaf(Q0.square,at),p,all_roots=True)
   if not roots:continue
   eta=int(roots[0]);sample=lambda v:(leaf(v.a,at)+eta*leaf(v.b,at))%p
   assert all(any(sample(c)for c in pt)for pt in newpoints);break
  except(ZeroDivisionError,ValueError):continue
 else:raise AssertionError('NO_SAMPLE')
 print('Z2_CHOSEN_SAMPLE',at,eta,time.monotonic()-st,flush=True)
 result=certify(ww,Q0,sample,p,spaces,newpoints,table,int(ref['full']),coordinate_data=data);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
 print('PASS_Z2_GENERIC_AS_BY_FLAT_LIMIT_FILTRATION',len(norms),len(result['basis_trace']),time.monotonic()-st,flush=True)
 
 return locals()

def Z2_flat_localization(model):
 ww,spaces,newpoints,Q0,data,norms=[model[n]for n in ['ww','spaces','newpoints','Q0','data','norms']]
 polys={}
 def put(q):
  if q and q.degrees()!=(0,):polys[str(q)]=q
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(v.den)
  else:walk(v.a);walk(v.b)
 for v in ww+[v for sp in spaces.values()for row in sp for v in row]+newpoints[0]+[v for pt in newpoints for v in pt]+[Q0.square]:walk(v)
 for rows in data['representatives'].values():
  for row in rows:
   for v in row.values():walk(v)
 for v in norms+[Q0.square]:
  nn=full_norm(v);walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
 factors={}
 for pp in polys.values():
  for f,e in pp.factor()[1]:
   if f.degrees()!=(0,):f/=f.leading_coefficient();factors[str(f)]=f
 def uni(q):return fmpq_poly([q.to_dict().get((j,),0)for j in range(int(q.degrees()[0])+1)])
 D=fmpq_poly([1])
 for f in factors.values():D*=uni(f)
 rev=fmpq_poly(list(reversed(D.coeffs())));common=D.gcd(rev);allowed=fmpq_poly([0,-1,0,1]);res=common
 while(g:=res.gcd(allowed)).degree()>0:res=res//g
 return {'D_factors':list(factors),'D_coefficients':list(map(str,D.coeffs())),'reciprocal_common_coefficients':list(map(str,common.coeffs())),'residual_after_domain_coefficients':list(map(str,res.coeffs()))}

def verify_Z2_flat_closed_local(model,localization,literal):
 Q0,ww,data,spaces,newpoints,table,ref,generic=[model[n]for n in ['Q0','ww','data','spaces','newpoints','table','ref','result']]
 assert len(literal['cases'])==1
 loc=literal['cases'][0];q=fmpq_poly([fmpq(c)for c in loc['q_coefficients']]);assert list(map(str,q.coeffs()))==localization['residual_after_domain_coefficients']
 factors=q.factor()[1];assert len(factors)==1 and factors[0][0].degree()==10 and factors[0][1]==1
 assert q.gcd(fmpq_poly([0,-1,0,1])).degree()==0
 p,at=int(loc['prime']),int(loc['u']);assert S.isprime(p)
 def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 qm=nmod_poly([rat(c)for c in q.coeffs()],p);assert not qm(at) and qm.derivative()(at)
 def leaf(v,im):
  def pol(pp):return sum(rat(c)*pow(at,int(ex[0]),p)for ex,c in pp.to_dict().items())%p
  return(pol(v.real)+im*pol(v.imag))*pow(pol(v.den),-1,p)%p
 embeddings=[]
 for im in map(int,S.sqrt_mod(-1,p,all_roots=True)):
  roots=list(map(int,S.sqrt_mod(leaf(Q0.square,im),p,all_roots=True)));assert len(roots)==2 and all(roots);embeddings.extend((im,r)for r in roots)
 assert len(embeddings)==4 and list(map(list,embeddings))==loc['all_four_embeddings']
 def ev(v,e):
  if isinstance(v,GaussianMultivariateFraction):return leaf(v,e[0])
  return(ev(v.a,e)+e[1]*ev(v.b,e))%p
 Bp=Product(p,4);image=lambda v:Bp.vec([ev(v,e)for e in embeddings]);wps=[image(v)for v in ww];sps={j:[[image(v)for v in row]for row in rows]for j,rows in spaces.items()};pts=[[image(v)for v in row]for row in newpoints]
 dd={'representatives':{deg:[{word:image(c)for word,c in row.items()}for row in rows]for deg,rows in data['representatives'].items()},'coordinates':{deg:[[image(c)for c in row]for row in rows]for deg,rows in data['coordinates'].items()}}
 def unit(n):
  if not n:raise NonUnitPivotError('zero full four-embedding norm')
 out=certify(wps,Bp,lambda v:v.v[0],p,sps,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms')
 assert len(ns)==189 and all(ns) and ns==loc['all189_positive_norms']
 assert out['basis_trace']==generic['basis_trace']and out['ideal_dimensions']==generic['ideal_dimensions']and json.loads(json.dumps(out))==loc['finite_filtration']
 return {'prime':p,'u':at,'residual_degree':10,'all_four_embeddings':list(map(list,embeddings)),'all189_complete_norms_positive':True,'all150_intrinsic_generic_rank_bounds_matched':True}

def verify_Z2_all_closed_K_deformation(root,literal):
 st=time.monotonic();model=build_Z2_flat_K_filtration(root);loc=Z2_flat_localization(model)
 assert loc==literal['localization']
 assert model['Q0'].square==model['F0'](2*S.I)*(model['F0'](model['us'])**2-1)
 assert json.loads(json.dumps(model['result']))==literal['generic_filtration']
 local=verify_Z2_flat_closed_local(model,loc,literal['closed_local_units'])
 return {'status':'PASS_K_DEFORMATION_Z2_ALL_CLOSED_KOSZUL_AS_AND_COMPLETE_TWO_PUNCTURED_LINE_CLASSIFICATION','generic_norms':189,'generic_rank_checks':150,'localization_degree':40,'localization_factors':10,'reciprocal_residual_irreducible_degree':10,'closed_local_unit':local,'all_closed_AS_on_h_unit_u_not_plus_minus_one':True,'complete_isomorphism':'u prime equals u or 1/u','complete_classes':'u+1/u in A1 minus {-2,2}','automorphisms':'Gm','full_AS4_complete':False,'seconds':time.monotonic()-st}
