from pathlib import Path
import json,itertools,sys,sympy as sp
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
proofs=[]
def certify_closed_points(K,kval,rr,rec,ell0,ell1,G,rho):
 assert G.degree()==2;Kz=K.zero;Ko=K.one
 class Adapter:
  zero=Kz;one=Ko
  def __call__(self,v):
   if isinstance(v,type(Ko)):return v
   try:return K.convert(v)
   except Exception:return K.from_sympy(sp.sympify(v))
 ba=Adapter();bq=G.to_dict().get((1,),Kz);cq=G.to_dict().get((0,),Kz);Q=NativeQuadraticFunctionField(ba,bq*bq-4*cq)
 def lift(v):return NativeQuadraticFraction(Q,v,Kz)
 qq=(-lift(bq)+Q.generator)/2;bb=lift(ell0)+lift(ell1)*qq;cc=qq
 if rec['swap_b_c']:bb,cc=cc,bb
 psi=[Q.one,bb,cc,lift(rho)]if rec['chart']=='a1'else[Q.zero,bb,cc,Q.one]
 # Number-field embeddings choose minors only; all products and unit norms are exact.
 root_expr=sp.real_root(-2,3);extra=sp.sqrt(47)if kval==-4 else sp.Integer(0);assert sp.expand(K.ext.as_expr()-root_expr-sp.I-extra)==0
 for trial in sp.primerange(1009,20000):
  if trial%4!=1:continue
  prime=int(trial);am=sp.nthroot_mod(-2,3,prime,all_roots=True)
  if not am:continue
  imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);alpha_mod=int(am[0]);extras=[0]if kval==4 else sp.sqrt_mod(47,prime,all_roots=True)
  if not extras:continue
  extra_mod=int(extras[0]);theta_mod=(imod+alpha_mod+extra_mod)%prime
  def sampleK(co):
   out=0
   for c in co.to_list():out=(out*theta_mod+int(c.numerator)*pow(int(c.denominator)%prime,-1,prime))%prime
   return out
  try:qroots=sp.sqrt_mod(sampleK(Q.square),prime,all_roots=True)
  except ValueError:continue
  if qroots:break
 assert qroots;qm=int(qroots[0])
 def sample(v):return(sampleK(v.a)+qm*sampleK(v.b))%prime
 def normalize(v):
  for c in v:
   if c.norm():return[x/c for x in v]
  for m in range(7):
   c=sum((Q(m**j)*x for j,x in enumerate(v)),Q.zero)
   if c.norm():return[x/c for x in v]
  return None
 psi=normalize(psi);assert psi is not None
 RQ=[[lift(c)for c in row]for row in rr]
 def nextpoint(p,number):
  MM=[[sum((RQ[4*i+j][k]*p[j]for j in range(4)),Q.zero)for k in range(6)]for i in range(4)];EE,rank=nmod_mat([[sample(c)for c in row]for row in MM],prime).rref();assert rank==3
  for cols in itertools.combinations(range(6),3):
   out=[]
   for deleted in range(4):
    rows=[j for j in range(4)if j!=deleted];value=Q.zero
    for pm in itertools.permutations(range(3)):
     co=Q((-1)**(deleted+sum(pm[a]>pm[b]for a in range(3)for b in range(a+1,3))))
     for a,b in enumerate(pm):co*=MM[rows[a]][cols[b]]
     value+=co
    out.append(value)
   out=normalize(out)
   if out is not None:
    assert all(not sum((out[i]*MM[i][j]for i in range(4)),Q.zero)for j in range(6));print('CLOSED_POINT_KERNEL_PASS',kval,number,flush=True);return out
  raise AssertionError('No common unit cofactor coordinate')
 cycle=[psi]
 for j in range(3):cycle.append(nextpoint(cycle[-1],j))
 assert nextpoint(cycle[-1],3)==psi
 ii=K.from_sympy(sp.I);points=[[Q.zero,Q.one,lift(ii),Q.zero],[Q.zero,Q.one,-lift(ii),Q.zero]]+cycle
 ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 CC=[[feval(c)for c in row]for row in C];LL=[[feval(c)for c in row]for row in frame];FC=[[sum((LL[i][j]*CC[j][k]for j in range(12)),Kz)for k in range(12)]for i in range(16)];WW=[[sum((FC[i][k]*LL[j][k]for k in range(12)),Kz)for j in range(16)]for i in range(16)];wd=[lift(c)for row in WW for c in row]
 def unit(nn):
  if not nn:raise NonUnitPivotError('closed auxiliary norm zero')
 result=certify(wd,Q,sample,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==197
 rec2={'k':kval,'status':'PASS_CLOSED_CHART_POLE_CYCLE_AND_11_IDEAL_KOSZUL_FILTRATION','field_degree':int(K.mod.degree()),'unit_norm_count':len(norms),'filtration':result};proofs.append(rec2);print(rec2['status'],kval,flush=True)
s=Path('work/3746_chart_pole_direct_points.py').read_text();s=s.replace("results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True)\ns=Path", "results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True);certify_closed_points(K,kval,rr,rec,ell0,ell1,G,rho if rec['chart']=='a1'else None)\ns=Path");exec(compile(s,'direct_closed_point_quadric_models','exec'));Path('work/3747_chart_pole_cycle_filtration.json').write_text(json.dumps({'status':'PASS_BOTH_CLOSED_CHART_POLE_MODELS_KOSZUL','proofs':proofs},indent=2)+'\n')
