"""All closed Gaussian vertical K deformations over QQ(i), with opposite/conjugate transfer."""
from pathlib import Path
import time,json,itertools,functools
import sympy as S
from flint import fmpq_poly,fmpq_mpoly,nmod_poly,fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_fzero_uniform_Koszul import echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product
from first_I_K_deformation_Z2_all_closed import build_homogeneous_K_point_model,Z2_flat_localization

from exact_gaussian_polynomial import *
from flint import fmpq_mpoly_ctx
def build_Zmi_flat_K_filtration(root):
 d=build_homogeneous_K_point_model(root);st=time.monotonic()
 F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in ['F','U','kk','ii','Q','points','coordinate_data','W','us']]
 F0=GaussianMultivariateFunctionField(us);U0=F0(us);ki=F0(S.I);i0=F0(S.I);linear=kk-ii;quad=F.context.gens()[1]**2+1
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
 print('ALL11_FLAT_LIMIT_SPACES_Zmi_READY',charts,time.monotonic()-st,flush=True)
 newpoints=[];table={}
 for sj,(smaller,letter,target)in oldtable.items():
  before=len(spaces[smaller]);chosen=None
  for row in spaces[sj]:
   ee,ps=echelon(spaces[smaller]+[row],4,Q0)
   if len(ps)==before+1:chosen=row;break
  assert chosen is not None;table[sj]=(smaller,len(newpoints),target);newpoints.append(chosen)
 print('ALL11_EDGE_GENERATORS_Zmi_READY',time.monotonic()-st,flush=True)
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
 print('Zmi_CHOSEN_SAMPLE',at,eta,time.monotonic()-st,flush=True)
 result=certify(ww,Q0,sample,p,spaces,newpoints,table,int(ref['full']),coordinate_data=data);norms=result.pop('pivot_norms');assert all(full_norm(v)for v in norms)
 print('PASS_Zmi_GENERIC_AS_BY_FLAT_LIMIT_FILTRATION',len(norms),len(result['basis_trace']),time.monotonic()-st,flush=True)
 
 return locals()

def build_Gaussian_Zmi_localization(model):
 st=time.monotonic();ww,spaces,newpoints,Q0,data,norms,us=[model[n]for n in ['ww','spaces','newpoints','Q0','data','norms','us']]
 cache={};desired={}
 def parts(v):
  kk0=(str(v.real),str(v.imag),str(v.den))
  if kk0 not in cache:
   n=(uni(v.real),uni(v.imag));d=(uni(v.den),z);g=gcd(n,d);cache[kk0]=(exact(n,g),exact(d,g))
  return cache[kk0]
 def put(a):
  if nz(a)and deg(a)>0:a=monic(a);desired[key(a)]=a
 def walk(v):
  if isinstance(v,GaussianMultivariateFraction):put(parts(v)[1])
  else:walk(v.a);walk(v.b)
 for v in ww+[v for sp in spaces.values()for row in sp for v in row]+[v for pt in newpoints for v in pt]+[Q0.square]:walk(v)
 for rows in data['representatives'].values():
  for row in rows:
   for v in row.values():walk(v)
 for v in norms+[Q0.square]:
  if not isinstance(v,GaussianMultivariateFraction):v=full_norm(v)
  n,d=parts(v);put(n);put(d)
 print('NATIVE_GAUSSIAN_REDUCED_SOURCE_POLYNOMIALS',len(desired),len(cache),time.monotonic()-st,flush=True)
 r1=(fmpq_poly([-7,1]),fmpq_poly([24]));r2=(fmpq_poly([fmpq(-7,625),1]),fmpq_poly([fmpq(-24,625)]));domainD=mul(r1,r2)
 pool={};supports={}
 def qqkey(f):f=f/f.leading_coefficient();return tuple(map(str,f.coeffs()))
 for gp in list(desired.values())+[domainD]:
  nn=norm(gp);co,fs=nn.factor();back=fmpq_poly([co]);ks=[]
  for f,e in fs:
   back*=f**e
   if f.degree()==0:continue
   f=f/f.leading_coefficient();k0=qqkey(f);ks.append(k0)
   pool.setdefault(k0,{'poly':f,'witnesses':[]})['witnesses'].append(gp)
  assert back==nn;supports[key(gp)]=ks
 print('QQ_IRREDUCIBLE_FACTOR_POOL',len(pool),time.monotonic()-st,flush=True)
 for ix,(k0,item)in enumerate(pool.items()):
  f=item['poly'];fg=(f,z);rs=None
  for witness in item['witnesses']:
   h=gcd(fg,witness)
   if 0<deg(h)<f.degree():
    assert 2*deg(h)==f.degree();rs=[h,monic(exact(fg,h))];break
  if rs is None:
   if f.degree()%2:rs=[monic(fg)]
   else:
    sp=S.Poly(sum(S.Rational(str(c))*us**j for j,c in enumerate(f.coeffs())),us,domain=S.QQ_I);co,ff=sp.factor_list();assert all(e==1 for g,e in ff);rs=[fromsym(g)for g,e in ff]
  back=GP1
  for r in rs:back=mul(back,r)
  assert monic(back)==monic(fg);item['Gaussian_factors']=rs
  print('NATIVE_GAUSSIAN_SPLIT',ix,'QQdegree',f.degree(),'pieces',list(map(deg,rs)),time.monotonic()-st,flush=True)
 factors={}
 for gp in desired.values():
  selected=[]
  for k0 in supports[key(gp)]:
   for r in pool[k0]['Gaussian_factors']:
    if not nz(divrem(gp,r)[1]):selected.append(r);factors[key(r)]=r
  left=gp
  for r in selected:
   while deg(left)>=deg(r):
    q,rem=divrem(left,r)
    if nz(rem):break
    left=q
  assert deg(left)==0
 print('ALL_GAUSSIAN_SOURCE_FACTOR_SUPPORTS_COMPLETE',len(factors),time.monotonic()-st,flush=True)
 star={key(r):r for f in factors.values()if deg(r:=reciprocal(f))>0};common={k0:r for k0,r in factors.items()if k0 in star};allowed={key(a)for a in[(fmpq_poly([0,1]),z),(fmpq_poly([-1,1]),z),(fmpq_poly([1,1]),z),r1,r2]};res={k0:r for k0,r in common.items()if k0 not in allowed}
 print('GAUSSIAN_COMMON_AND_RESIDUAL',len(common),len(res),'degrees',sum(map(deg,res.values())),time.monotonic()-st,flush=True)
 literal={'D_factors':[enc(r)for r in factors.values()],'D_degree':sum(map(deg,factors.values())),'common_factors':[enc(r)for r in common.values()],'residual_factors':[enc(r)for r in res.values()],'excluded_domain':[enc(r)for r in[r1,r2]]}
 return locals()

def verify_Gaussian_Zmi_local_units(model,cover,literal):
 Q0,ww,data,spaces,newpoints,table,ref,generic=[model[n]for n in ['Q0','ww','data','spaces','newpoints','table','ref','result']]
 parts,res,r1,r2=[cover[n]for n in ['parts','res','r1','r2']];leaves=[]
 def gather(v):
  if isinstance(v,GaussianMultivariateFraction):leaves.append(v)
  else:gather(v.a);gather(v.b)
 for v in ww+[v for sp in spaces.values()for row in sp for v in row]+[v for pt in newpoints for v in pt]+[Q0.square]:gather(v)
 for coll in [data['coordinates'],data['representatives']]:
  for rows in coll.values():
   for row in rows:
    for v in (row.values()if isinstance(row,dict)else row):gather(v)
 covered=set();reports=[];assert len(literal['reciprocal_cases'])==3
 for loc in literal['reciprocal_cases']:
  q=dec(loc['q_Gaussian']);assert deg(q)==2 and key(q)in res and key(reciprocal(q))in res
  covered|={key(q),key(reciprocal(q))};ff=norm(q).factor()[1];assert len(ff)==1 and ff[0][0].degree()==4 and ff[0][1]==1
  assert all(nz(divrem(parts(v)[1],q)[1])for v in leaves),'Source pole at Gaussian prime'
  p,im,at=int(loc['prime']),int(loc['i']),int(loc['u']);assert S.isprime(p)and(im*im+1)%p==0
  def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  def peval(pp):return sum(rat(c)*pow(at,j,p)for j,c in enumerate(pp.coeffs()))%p
  def geval(gp):return(peval(gp[0])+im*peval(gp[1]))%p
  qm=nmod_poly([(rat(q[0][j])+im*rat(q[1][j]))%p for j in range(3)],p);assert qm.degree()==2 and not qm(at)and qm.derivative()(at)
  assert all(geval(a)for a in[(fmpq_poly([0,1]),z),(fmpq_poly([-1,1]),z),(fmpq_poly([1,1]),z),r1,r2])
  def leaf(v):
   n,d=parts(v);return geval(n)*pow(geval(d),-1,p)%p
  roots=list(map(int,S.sqrt_mod(leaf(Q0.square),p,all_roots=True)));assert len(roots)==2 and all(roots)and roots==loc['all_two_eta_roots']
  def ev(v,rt):
   if isinstance(v,GaussianMultivariateFraction):return leaf(v)
   return(ev(v.a,rt)+rt*ev(v.b,rt))%p
  Bp=Product(p,2);image=lambda v:Bp.vec([ev(v,rt)for rt in roots]);wps=[image(v)for v in ww];sps={j:[[image(v)for v in row]for row in rows]for j,rows in spaces.items()};pts=[[image(v)for v in row]for row in newpoints]
  for sj,(smaller,letter,target)in table.items():
   weights=loc['edge_weights'][str(sj)];assert len(weights)==len(spaces[sj]);lifted=[sum((Q0(int(weights[j]))*spaces[sj][j][c]for j in range(len(weights))),Q0.zero)for c in range(4)];ee,ps=echelon(spaces[smaller]+[lifted],4,Q0);assert len(ps)==len(spaces[sj])==len(spaces[smaller])+1;pts[letter]=[image(v)for v in lifted]
  dd={'representatives':{d:[{word:image(c)for word,c in row.items()}for row in rows]for d,rows in data['representatives'].items()},'coordinates':{d:[[image(c)for c in row]for row in rows]for d,rows in data['coordinates'].items()}}
  def unit(n):
   if not n:raise NonUnitPivotError('zero complete norm over the two eta embeddings of QQ(i)')
  out=certify(wps,Bp,lambda v:v.v[0],p,sps,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms');assert len(ns)==189 and all(ns)and ns==loc['all189_positive_Gaussian_base_norms']
  assert out['basis_trace']==generic['basis_trace']and out['ideal_dimensions']==generic['ideal_dimensions']and json.loads(json.dumps(out))==loc['finite_filtration']
  reports.append({'q_Gaussian':enc(q),'prime':p,'Gaussian_reduction_of_i':im,'u':at,'all_two_eta_roots':roots,'all189_complete_Gaussian_base_norms_positive':True,'char0_edge_quotient_ranks_verified':True,'all150_generic_rank_bounds_matched':True})
 assert covered==set(res)
 # All canonical coordinate denominators are supported by the recorded D.
 for rows in data['coordinates'].values():
  for row in rows:
   for v in row:
    for co in [v.a,v.b]:
     left=parts(co)[1]
     for r in cover['factors'].values():
      while deg(left)>=deg(r):
       qq,rem=divrem(left,r)
       if nz(rem):break
       left=qq
     assert deg(left)==0
 return reports

def verify_Gaussian_vertical_transfers(model):
 d=model['d']['d'];F,us,W=[d[n]for n in ['F','us','W']]
 def conj(v):return GaussianMultivariateFraction(v.K,v.real,-v.imag,v.den,False)
 for a,b,c,e in itertools.product(range(4),repeat=4):assert W[64*a+16*b+4*c+e]==-conj(W[64*e+16*c+4*b+a])
 G=GaussianMultivariateFunctionField(us);U=G(us);ii=G(S.I)
 def evaluate(v,k):
  def pol(pp):return sum((G(S.Rational(str(co)))*U**int(ex[0])*k**int(ex[1])for ex,co in pp.to_dict().items()),G.zero)
  return(pol(v.real)+ii*pol(v.imag))/pol(v.den)
 wm=[evaluate(v,ii)for v in W];wp=[evaluate(v,-ii)for v in W]
 for a,b,c,e in itertools.product(range(4),repeat=4):assert wp[64*a+16*b+4*c+e]==-conj(wm[64*e+16*c+4*b+a])
 cc=fmpq_mpoly_ctx.get(('u','Z'));u,Z=cc.gens();DD=(Z-2)**4*(u+1)**2-64*u*(Z-3)**2;equation=625*DD-(Z-2)**4*(625*(u*u+1)-(4382+14976*Z)*u)
 assert not divmod(equation,Z*Z+1)[1]
 assert ((4382+14976*Z)**2-4*625**2).gcd(Z*Z+1)==cc.constant(1)
 return {'all256_generic_formal_opposite_tensor_identities':True,'all256_specialized_signed_reversal_conjugation_identities_between_Z_minus_i_and_plus_i':True,'D_factorization_mod_Z_squared_plus_one':True,'lambda_formula':'(4382+14976 Z)/625','lambda_not_plus_or_minus_2':True,'transfer_is_AS_and_Koszul_preservation_not_k_linear_isomorphism':True}

def verify_Gaussian_vertical_all_closed(root,literal):
 st=time.monotonic();model=build_Zmi_flat_K_filtration(root);cover=build_Gaussian_Zmi_localization(model)
 assert json.loads(json.dumps(model['result']))==literal['generic_filtration']and cover['literal']==literal['Gaussian_localization']
 assert model['Q0'].square==model['F0']((3+39*S.I)/20)*(model['F0'](model['us'])**2-1)
 local=verify_Gaussian_Zmi_local_units(model,cover,literal['closed_local_units']);transfer=verify_Gaussian_vertical_transfers(model)
 return {'status':'PASS_K_DEFORMATION_Z_SQUARED_PLUS_ONE_ALL_CLOSED_AS_CRITERION_AND_COMPLETE_CLASSES','base_DVR_field':'QQ(i)','generic_norms':189,'generic_rank_checks':150,'Gaussian_localization_degree':128,'Gaussian_localization_factor_count':31,'Gaussian_reciprocal_residual_count':6,'Gaussian_local_case_count':3,'local_units':local,'opposite_conjugate_transfer':transfer,'AS_iff_on_allowed_h_unit_u_not_plus_minus_one':'u+1/u != (4382+14976 Z)/625','all_AS_members_Koszul':True,'complete_classes':'u+1/u in A1 minus {-2,2,(4382+14976 Z)/625}, for each fixed Z²=-1 and Nak sign','automorphisms':'Gm','Z_values_and_opposite_Nak_signs_not_k_linearly_isomorphic':True,'full_AS4_complete':False,'seconds':time.monotonic()-st}
