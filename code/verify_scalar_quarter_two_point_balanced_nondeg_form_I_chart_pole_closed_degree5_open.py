from pathlib import Path
import sys,json,itertools,time,sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_chart_pole_closed_degree5_open'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in ['family_input','family_proof','seed_filtration_input','h_open_proof','h_open_certificate','prior_open_proof','prior_open_certificate','normalizer_proof']:
 assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
begin=time.monotonic();hv=sp.Symbol('h');B=GaussianMultivariateFunctionField(hv);hh=B(hv);H=NativeQuadraticFunctionField(B,hh**3*(hh**3-6));kk=H.generator
ss=(-(6*H(hh)**6+11*H(hh)**3+3)+(2*H(hh)**3+1)*kk)/(8*H(hh)**9+36*H(hh)**6+36*H(hh)**3+9)
D=json.loads((ROOT/inp['family_input']).read_text());qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def evalq(q,vs,F):
 out=F.zero
 for m,c in q.to_dict().items():
  term=F(sp.Rational(str(c)))
  for v,e in zip(vs,m):
   if e:term*=v**e
  out+=term
 return out
q2=fmpq_mpoly(D['quadrics'][1],qc);f2num=H.zero;f2den=H.zero
for m,c in q2.to_dict().items():
 if m[3]or m[4]:continue
 term=H(sp.Rational(str(c)))*ss**m[0]*H(hh)**m[2]
 if m[1]==2:f2den+=term
 else:assert m[1]==0;f2num+=term
F=NativeQuadraticFunctionField(H,-f2num/f2den)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
h=lf(H(hh));s=lf(ss);f=F.generator;x=1/h-h*h;zero=F.zero;one=F.one
assert all(not evalq(fmpq_mpoly(q,qc),[s,f,h,zero,zero],F)for q in D['quadrics'])
vals=[h,s,f,x,zero,zero];den=evalq(fmpq_mpoly(D['auxiliary_denominator'],ac),vals,F);uu,g,j=[evalq(fmpq_mpoly(q,ac),vals,F)/den for q in D['auxiliary_numerators']];V=[zero]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*(-2*h*s+uu);V[3]=-2*h*s-2*uu;V[6]=-uu;V[8]=h*uu;V[11]=one
for jj,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[evalq(fmpq_mpoly(q,pc),[x,zero,zero],F)for q in row];V[jj]=-sum((cs[k]*V[k]for k in range(12)if k!=jj),zero)/cs[jj]
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalq(fmpq_mpoly(q,pc),[x,zero,zero],F)*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x)]]):
 for row,c in terms:frame[row][col]=c
im=lf(H(B(sp.I)))
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
print('EXACT_AXIS_QUADRICS_AND_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,flush=True)
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring
from flint import nmod_mat
from exact_multivariate_hilbert import hilbert
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
proofs=[]
def certify_closed_points(K,kval,rr,rec,ell0,ell1,G,rho):
 assert G.degree()==2;Kz=K.zero;Ko=K.one
 assert rec['chart']=='a1'
 ak=K.from_sympy(sp.real_root(-2,3));ik=K.from_sympy(sp.I)
 expected_rho=Ko/ak if kval==4 else(-Ko+ik*K.from_sympy(sp.sqrt(47)))/(K.convert(8)*ak)
 assert rho==expected_rho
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
 ref=json.loads((ROOT/inp['seed_filtration_input']).read_text());subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 CC=[[feval(c)for c in row]for row in C]
 import functools
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return Ko
  return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Kz)
 assert pf(tuple(range(6)))
 LL=[[feval(c)for c in row]for row in frame];FC=[[sum((LL[i][j]*CC[j][k]for j in range(12)),Kz)for k in range(12)]for i in range(16)];WW=[[sum((FC[i][k]*LL[j][k]for k in range(12)),Kz)for j in range(16)]for i in range(16)];wd=[lift(c)for row in WW for c in row]
 CM=[[heval(c.a)-fv*heval(c.b)for c in row]for row in C]
 LM=[[sum((LL[i][j]*CM[j][k]for j in range(12)),Kz)for k in range(12)]for i in range(16)]
 WM=[[sum((LM[i][k]*LL[j][k]for k in range(12)),Kz)for j in range(16)]for i in range(16)]
 signs=[1,-1,1,-1];wordsigns=[signs[i]*signs[j]for i in range(4)for j in range(4)]
 assert all(WM[i][j]==-wordsigns[i]*wordsigns[j]*WW[i][j]for i in range(16)for j in range(16))
 def unit(nn):
  if not nn:raise NonUnitPivotError('closed auxiliary norm zero')
 result=certify(wd,Q,sample,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==197
 rec2={'k':kval,'exact_sign_covariance_components':256,'actual_unit_norms':[[str(c)for c in n.to_list()]for n in norms],'status':'PASS_CLOSED_CHART_POLE_CYCLE_AND_11_IDEAL_KOSZUL_FILTRATION','field_degree':int(K.mod.degree()),'unit_norm_count':len(norms),'filtration':result};proofs.append(rec2);print(rec2['status'],kval,flush=True)
results=[]
def analyze(K,kval,rr):
 z0,o=K.zero,K.one;ii=K.from_sympy(sp.I);up=[z0,o,ii,z0];um=[z0,o,-ii,z0]
 def mm(v):return[[sum((rr[4*i+j][col]*v[j]for j in range(4)),z0)for i in range(4)]for col in range(6)]
 mu=mm(up);A=DM(mu,(6,4),K);assert A.rank()==3;ann=A.transpose().nullspace().to_list();assert len(ann)==3
 constraints=[[sum((v[col]*sum((rr[4*i+k][col]*um[i]for i in range(4)),z0)for col in range(6)),z0)for k in range(4)]for v in ann];E,piv=DM(constraints,(3,4),K).rref();rows=E.to_list();rank=len(piv);rec={'k':kval,'mixed_constraint_rank':rank,'constraint_rref':[[str(K.to_sympy(c))for c in row]for row in rows[:rank]]};print('CLOSED_MIXED_PLANE',rec,flush=True)
 if rank!=1:results.append(rec);return
 n=rows[0];assert not n[1]and not n[2]
 if n[3]:rho=-n[0]/n[3];point=[{(0,0):o},{(1,0):o},{(0,1):o},{(0,0):rho}];rec['chart']='a1'
 else:assert n[0];point=[{},{(1,0):o},{(0,1):o},{(0,0):o}];rec['chart']='a0_d1'
 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   v=out.get(m,z0)+c
   if v:out[m]=v
   elif m in out:del out[m]
  return out
 def mul(a,b):
  out={}
  for ma,ca in a.items():
   for mb,cb in b.items():
    m=(ma[0]+mb[0],ma[1]+mb[1]);v=out.get(m,z0)+ca*cb
    if v:out[m]=v
    elif m in out:del out[m]
  return out
 def scale(a,c):return{m:v*c for m,v in a.items()if v*c}
 M=[[{}for j in range(6)]for i in range(4)]
 for i in range(4):
  for j in range(6):
   for l in range(4):M[i][j]=add(M[i][j],scale(point[l],rr[4*i+l][j]))
 wedge={():{(0,0):o}}
 for i in range(4):
  out={}
  for cc in itertools.combinations(range(6),i+1):
   q={}
   for k,j in enumerate(cc):
    if wedge.get(cc[:k]+cc[k+1:])and M[i][j]:q=add(q,scale(mul(wedge[cc[:k]+cc[k+1:]],M[i][j]),K.convert(-1 if(i+k)%2 else 1)))
   if q:out[cc]=q
  wedge=out
 polys=list(wedge.values());mons=sorted({m for p in polys for m in p},key=lambda m:(-sum(m),-m[0],-m[1]));EM,ps=DM([[p.get(m,z0)for m in mons]for p in polys],(len(polys),len(mons)),K).rref();basis=[{m:c for m,c in zip(mons,row)if c}for row in EM.to_list()if any(row)];rec['minor_polynomial_count']=len(polys);rec['minor_span_rank']=len(ps);rec['monomial_count']=len(mons)
 linear=[p for p in basis if all(sum(m)<=1 for m in p)]
 if any(p.get((0,0))and len(p)==1 for p in linear):rec['status']='POINT_CHART_EMPTY_BY_CONSTANT_MINOR_SPAN';results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True);return
 lines=[p for p in linear if p.get((1,0))or p.get((0,1))]
 if not lines:rec['status']='NO_LINEAR_POINT_EQUATION_FOUND';results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True);return
 line=lines[0]
 if not line.get((1,0)):
  polys=[{(b,a):c for(a,b),c in p.items()}for p in polys];line={(b,a):c for(a,b),c in line.items()};rec['swap_b_c']=True
 else:rec['swap_b_c']=False
 ell0=-line.get((0,0),z0)/line[(1,0)];ell1=-line.get((0,1),z0)/line[(1,0)];PR,zz=ring('zz',K);G=PR.zero
 for p in polys:
  out={}
  for (a,b),c in p.items():
   for u in range(a+1):out[b+u]=out.get(b+u,z0)+c*K.convert(sp.binomial(a,u))*ell0**(a-u)*ell1**u
  q=PR.from_dict({(j,):c for j,c in out.items()if c})
  if q:G=q if not G else G.gcd(q)
 G=G.monic()if G else G;rec['status']='DIRECT_POINT_CHART_GCD';rec['gcd_degree']=G.degree()if G else None;rec['ell0']=[str(c)for c in ell0.to_list()];rec['ell1']=[str(c)for c in ell1.to_list()];rec['gcd_coefficients']={str(m[0]):[str(q)for q in c.to_list()]for m,c in G.to_dict().items()}if G else{};rec['field_minpoly']=[str(c)for c in K.mod.to_list()];results.append(rec);print('DIRECT_POINT_RESULT',rec,flush=True);certify_closed_points(K,kval,rr,rec,ell0,ell1,G,rho if rec['chart']=='a1'else None)
oldH,oldF=H,F;records=[]
for kval in[4,-4]:
 alpha_expr=sp.real_root(-2,3);generators=[sp.I,alpha_expr]if kval==4 else[sp.I,alpha_expr,sp.sqrt(47)];K=sp.QQ.algebraic_field(*generators);alpha=K.from_sympy(alpha_expr);ki=K.from_sympy(sp.I);fv=alpha if kval==4 else ki*K.from_sympy(sp.sqrt(47))*alpha/K.convert(17)
 def base_eval(c):
  def ev(q):return sum((K.convert(sp.Rational(str(co)))*alpha**int(m[0])for m,co in q.to_dict().items()),K.zero)
  de=ev(c.den);assert de;return(ev(c.real)+ki*ev(c.imag))/de
 def heval(c):return base_eval(c.a)+K.convert(kval)*base_eval(c.b)
 def feval(c):return heval(c.a)+fv*heval(c.b)
 assert alpha**3==K.convert(-2);assert fv*fv==heval(oldF.square)
 rr=[[feval(c)for c in row]for row in R];RM=DM(rr,(16,6),K);assert RM.rank()==6
 rels=[[(i,j,rr[4*i+j][k])for i in range(4)for j in range(4)if rr[4*i+j][k]]for k in range(6)];HD,rep=hilbert(rels,K,3);record={'k':kval,'field_degree':int(K.mod.degree()),'s':str(K.to_sympy(heval(ss))),'A_dimensions':HD,'degree3_report':rep};records.append(record);assert HD==[1,4,10,20];analyze(K,kval,rr)
assert len(proofs)==2 and [q['k']for q in proofs]==inp['models'] and all(q['unit_norm_count']==197 for q in proofs)
from flint import fmpq_poly
M=fmpq_poly([-1,0,0,-10,0,0,2]);hc=fmpq_mpoly_ctx.get(('h',));source=json.loads((ROOT/inp['h_open_certificate']).read_text());unit_records=[]
for j,z in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(z,hc).to_dict();n=max(m[0]for m in dc);p=fmpq_poly([dc.get((k,),0)for k in range(n+1)]);g,u,v=p.xgcd(M);assert g==fmpq_poly([1]);r=p%M;iv=u%M;assert(r*iv)%M==fmpq_poly([1]);unit_records.append({'source_index':j,'residue':[str(c)for c in r.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(unit_records)==57 and M.gcd(M.derivative())==fmpq_poly([1]);Z=fmpq_poly([0,1]);assert 2*(1-Z)**3+27*Z==-(Z+2)*(2*Z**2-10*Z-1)
assert -4*sp.Rational(-27,2)-27==27
prior=json.loads((ROOT/inp['prior_open_certificate']).read_text());factors=prior['remaining_q_factors'];assert [27,2]in factors;remaining=[v for v in factors if v!=[27,2]];assert len(remaining)==3 and sum(len(v)-1 for v in remaining)==inp['expected_new_degree'];assert all(sum(sp.Integer(c)*sp.Rational(-27,2)**j for j,c in enumerate(v))for v in remaining)
assert inp['expected_critical_point_count']==4 and inp['expected_other_point_count']==8
report={'status':'PASS_CLOSED_CHART_POLE_TWELVE_AS_CANDIDATES_SIX_CLASSES_AND_DEGREE5_OPEN','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'closed_point_quadric_models':results,'closed_koszul_filtrations':proofs,'other_h_unit_records':unit_records,'critical_point_count':4,'other_point_count':8,'geometric_point_count':12,'graded_class_count':6,'all_graded_automorphism_groups':'Gm','remaining_q_factors':remaining,'invariant_exclusion_degree':5,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Constructed axis family only; no ambient candidate exhaustion.','Remaining five-degree exclusions and full AS4classification remain open.'],'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
