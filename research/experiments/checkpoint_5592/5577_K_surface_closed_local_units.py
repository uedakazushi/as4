from pathlib import Path
import sys,json,time,itertools,math
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq,fmpq_mpoly,nmod_poly,fq_default,fq_default_ctx,fq_default_poly_ctx
from first_I_K_deformation_Z2_all_closed import build_gaussian_K_point_model
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from finite_quadratic_residue_product import quadratic_pivot_certificate
from apolar_finite_filtration_basis_trace import NonUnitPivotError
sys.path.insert(0,'work')
import importlib.util
sp=importlib.util.spec_from_file_location('finite_extension_work','work/5579_finite_extension_arithmetic.py');mod=importlib.util.module_from_spec(sp);sp.loader.exec_module(mod);FiniteExtension=mod.FiniteExtension
st=time.monotonic();m=build_gaussian_K_point_model('.');F,Q,W,points,coord=[m[n]for n in ['F','Q','W','points','coordinate_data']];ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));generic=json.load(open('work/5528_generic_K_deformation_finite_Koszul.json'))['finite_filtration'];fibs=json.load(open('work/5576_K_surface_fiber_orbits.json'));certify=quadratic_pivot_certificate()
class Product:
 def __init__(self,F,p,n):self.F,self.p,self.n=F,p,n;self.zero=Elt(self,(F.zero(),)*n);self.one=Elt(self,(F.one(),)*n)
 def __call__(self,v):
  if isinstance(v,Elt):assert v.B is self;return v
  return Elt(self,(self.F(v),)*self.n)
 def vec(self,v):return Elt(self,tuple(self.F(a)for a in v))
class Elt:
 __slots__=('B','v')
 def __init__(self,B,v):assert len(v)==B.n;self.B,self.v=B,v
 def __bool__(self):return any(self.v)
 def __eq__(self,v):return self.v==self.B(v).v
 def __neg__(self):return Elt(self.B,tuple(-a for a in self.v))
 def __add__(self,v):v=self.B(v);return Elt(self.B,tuple(a+b for a,b in zip(self.v,v.v)))
 __radd__=__add__
 def __sub__(self,v):return self+-self.B(v)
 def __rsub__(self,v):return self.B(v)+-self
 def __mul__(self,v):v=self.B(v);return Elt(self.B,tuple(a*b for a,b in zip(self.v,v.v)))
 __rmul__=__mul__
 def __truediv__(self,v):v=self.B(v);return Elt(self.B,tuple(a/b for a,b in zip(self.v,v.v)))
 def __rtruediv__(self,v):return self.B(v)/self
 def __pow__(self,n):return Elt(self.B,tuple(a**n for a in self.v))
 def norm(self):
  r=self.B.F.one()
  for a in self.v:r*=a
  co=list(map(int,r.to_list()));assert all(v==0 for v in co[1:]),('COMPLETE_PRODUCT_NOT_IN_FP',co)
  return co[0]
def rank(rows):
 a=[list(row)for row in rows];j=0
 for c in range(4):
  s=next((k for k in range(j,len(a))if a[k][c]),None)
  if s is None:continue
  a[j],a[s]=a[s],a[j];iv=1/a[j][c];a[j]=[v*iv for v in a[j]]
  for k in range(j+1,len(a)):
   v=a[k][c]
   if v:a[k]=[x-v*y for x,y in zip(a[k],a[j])]
  j+=1
  if j==len(a):break
 return j
reports=[];failed=[];budget=int(sys.argv[1])if len(sys.argv)>1 else len(fibs['groups'])
for ci,group in enumerate(fibs['groups'][:budget]):
 qid=group['representative'];fiber=fibs['fibers'][qid];success=False;errors=[]
 for p in map(int,S.primerange(193,3000)):
  if p%4!=1:continue
  def rat(c):c=fmpq(c);return int(c.numerator)*pow(int(c.denominator),-1,p)%p
  try:qm=nmod_poly([rat(c)for c in fiber['q']],p)
  except(ZeroDivisionError,ValueError):continue
  if qm.degree()!=fiber['q_degree']:continue
  for kap,mu in qm.roots():
   kap=int(kap)
   if int(mu)!=1:continue
   try:
    hs=[int(nmod_poly([rat(c)for c in co],p)(kap))for co in fiber['h']];hm=nmod_poly(hs,p);assert hm.degree()==fiber['u_degree']and hm.gcd(hm.derivative()).degree()==0
    L=1
    for fac,e in hm.factor()[1]:L=math.lcm(L,fac.degree());assert e==1
    nativeEF=fq_default_ctx(p,2*L,'a');EF=FiniteExtension(nativeEF);EP=fq_default_poly_ctx(nativeEF);hF=EP(hs);urs=hF.roots();assert len(urs)==fiber['u_degree']and all(int(e)==1 for u,e in urs)
    us=[EF(u)for u,e in urs];ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));assert len(ims)==2
    pcache={};lcache={}
    def pol(pp,u):
     key=(str(pp),tuple(map(int,u.to_list())))
     if key not in pcache:
      dd={}
      for (a,b),c in pp.to_dict().items():dd[int(a)]=(dd.get(int(a),0)+rat(c)*pow(kap,int(b),p))%p
      v=EF.zero()
      for a in range(max(dd.keys(),default=0),-1,-1):v=v*u+EF(dd.get(a,0))
      pcache[key]=v
     return pcache[key]
    def leaf(v,u,im):
     key=(str(v.real),str(v.imag),str(v.den),tuple(map(int,u.to_list())),im)
     if key not in lcache:lcache[key]=(pol(v.real,u)+im*pol(v.imag,u))/pol(v.den,u)
     return lcache[key]
    allowed=[fmpq_mpoly(v,F.context)for v in json.load(open('work/5570_K_surface_second_localization.json'))['allowed_factors_with_closed_vertical_parents']]
    assert all(pol(pp,u)for u in us for pp in allowed),'FINITE_REDUCTION_OUTSIDE_ALLOWED_OPEN'
    embeddings=[]
    for u in us:
     for im in ims:
      sq=leaf(Q.square,u,im);assert sq;eta=sq.sqrt();assert eta and eta*eta==sq;embeddings.extend((u,im,e)for e in [eta,-eta])
    assert len(embeddings)==4*fiber['u_degree']
    def ev(v,e):
     if isinstance(v,GaussianMultivariateFraction):return leaf(v,e[0],e[1])
     return ev(v.a,e)+e[2]*ev(v.b,e)
    Bp=Product(EF,p,len(embeddings));image=lambda v:Bp.vec([ev(v,e)for e in embeddings]);ww=[image(Q(v))for v in W];pts=[[image(v)for v in row]for row in points];spaces={int(j):[pts[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={};weights={}
    for sj,(smaller,letter,target)in ((int(j),tuple(v))for j,v in ref['filtration'].items()):
     rows=spaces[sj];found=False
     for t in range(17):
      ws=[t**j for j in range(len(rows))];candidate=[sum((rows[j][c]*ws[j]for j in range(len(rows))),Bp.zero)for c in range(4)]
      if all(rank([[v.v[e]for v in row]for row in spaces[smaller]]+[[v.v[e]for v in candidate]])==len(rows)for e in range(Bp.n)):
       table[sj]=(int(smaller),len(pts),int(target));pts.append(candidate);weights[sj]=ws;found=True;break
     assert found,('NO_UNIFORM_EDGE',sj)
    dd={'representatives':{deg:[{word:image(Q(c))for word,c in row.items()}for row in rows]for deg,rows in coord['representatives'].items()},'coordinates':{deg:[[image(Q(c))for c in row]for row in rows]for deg,rows in coord['coordinates'].items()}}
    def unit(n):
     if not n:raise NonUnitPivotError('zero complete finite fiber norm')
    out=certify(ww,Bp,lambda v:v.v[0],p,spaces,pts,table,int(ref['full']),coordinate_data=dd,unit_callback=unit,unit_pivot_search=True);ns=out.pop('pivot_norms');assert len(ns)==189 and all(ns);assert out['basis_trace']==generic['basis_trace']and json.loads(json.dumps(out['ideal_dimensions']))==generic['ideal_dimensions']
    enc=lambda a:list(map(int,a.to_list()));report={'q_id':qid,'q_degree':fiber['q_degree'],'u_degree':fiber['u_degree'],'prime':p,'kappa':kap,'finite_extension_degree':2*L,'finite_extension_modulus':list(map(int,EF.modulus().coeffs())),'all_embeddings':[{'u':enc(u),'i':im,'eta':enc(eta)}for u,im,eta in embeddings],'edge_weights':weights,'all189_positive_complete_norms':ns,'finite_filtration':out,'failed_attempt_count':len(errors)};reports.append(report);success=True;break
   except(ZeroDivisionError,ValueError,NonUnitPivotError,AssertionError)as exc:
    errors.append({'p':p,'kappa':kap,'type':type(exc).__name__,'detail':str(exc)[:160]});print('LOCAL_RETRY',ci,qid,p,kap,str(exc)[:100],flush=True)
  if success:break
 if not success:
  failed.append({'q_id':qid,'errors':errors});print('NO_POSITIVE_LOCAL_COVER',ci,qid,errors[-3:],flush=True);break
 Path('work/5577_K_surface_closed_local_units.json').write_text(json.dumps({'status':'POSITIVE_COMPLETE_FINITE_FIBER_PREFIX_NOT_YET_CHAR0_PROOF','cases':reports,'failed':failed,'expected_cases':len(fibs['groups']),'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_FINITE_SURFACE_FIBER',ci,qid,'qdeg',fiber['q_degree'],'udeg',fiber['u_degree'],'p/kappa/ext',p,kap,2*L,'sec',time.monotonic()-st,flush=True)
