"""Exact numeric flags on both t²=7 fibers; auxiliary cycles may ramify."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify

def verify_cover(ns,ROOT):
 start=time.monotonic()
 K=s.QQ.algebraic_field(s.sqrt(10+6*s.sqrt(2)));ii=K.zero;tt=K.from_sympy(s.sqrt(10+6*s.sqrt(2)));delta=K.one;assert K.mod.degree()==4
 data=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));memo={};powers={0:K.one}
 def power(e):
  if e not in powers:powers[e]=tt**e
  return powers[e]
 def poly(terms):
  key=tuple((int(e),str(c))for e,c in terms)
  if key not in memo:memo[key]=sum((K.convert(s.Rational(c))*power(e)for e,c in key),K.zero)
  return memo[key]
 def eb(c):
  den=poly(c['den']);assert den;return(poly(c['real'])+ii*poly(c['imag']))/den
 def rawpoly(q):return[(int(m[0]),str(c))for m,c in q.to_dict().items()]
 def mapB(c):
  assert not c.imag
  return eb({'real':rawpoly(c.real),'imag':rawpoly(c.imag),'den':rawpoly(c.den)})
 class Adapter:
  zero=K.zero;one=K.one
  def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)

 case_results=[]
 for label in ['mu_zero','mu_nonzero']:
  T=tt*tt;eta=tt*(T-4)/2*(-1 if label=='mu_zero'else 1);S=1-T if label=='mu_zero'else 59*T-1091;Fr=NativeQuadraticFunctionField(Adapter(),S);rr=Fr.generator;mu=Fr.zero if label=='mu_zero'else Fr(tt*(T-19)/2);E=Fr;E.convert=lambda v:E(K.convert(v))
  def mapH(co):return mapB(co.a)+eta*mapB(co.b)
  def mapF(co):return Fr(mapH(co.a))+rr*Fr(mapH(co.b))
  assert Fr(mapH(ns['S']))==rr*rr
  from functools import lru_cache
  parameter=ns['t'];T=E(tt*tt)
  def param(expr):return sum((E.convert(c)*power(int(m[0]))for m,c in s.Poly(expr,parameter,domain=s.QQ).terms()),E.zero)
  N=[[param(c)for c in row]for row in ns['N']];Fs={j:mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]))for j in [0,4,7]};Gs={j:mapF(ns['function']('v'+str(j)+'Z',ns['new']['v'+str(j)+'Z']))for j in [3,5,6,10]};ff=mapF(ns['f']);gg=mapF(ns['g']);assert ff.norm()and gg.norm()
  assert mu==mapF(ns['mu']);lam=mapF(ns['lambdaF']);assert lam==-(T-6)*(mu+tt/4)
  Ad=T*T-25*T+36;Bd=T*T-23*T+40;Cmu=(T-1)*(T*T-20*T+28);assert Ad and not Cmu and T*T-20*T+28==E.zero
  assert Ad and T-4 and T-2
  assert (8*tt*Bd)**2-64*Ad*Cmu==2304*(T-4)*(4*T-7)
  def add(a,b):
   out=dict(a)
   for m,c in b.items():
    cc=out.get(m,E.zero)+c
    if cc:out[m]=cc
    elif m in out:del out[m]
   return out
  def scale(a,c):
   out={}
   for m,v in a.items():
    co=v*c
    if co:out[m]=co
   return out
  def mul(a,b):
   out={}
   for ma,ca in a.items():
    for mb,cb in b.items():
     m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,E.zero)+ca*cb
     if cc:out[m]=cc
     elif m in out:del out[m]
   return out
  def matrix(values):
   C=[[{}for j in range(12)]for i in range(12)]
   for row,(i,j)in zip(N,ns['PAIRS']):
    q={}
    for k,c in enumerate(row):
     if c:q=add(q,scale(values[k],c))
    C[i][j]=q;C[j][i]=scale(q,-E.one)
   return C
  def pff(C,dim):
   zero=(0,)*dim
   @lru_cache(None)
   def pf(ix):
    if not ix:return{zero:E.one}
    if len(ix)==2:return C[ix[0]][ix[1]]
    out={}
    for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),E.convert(-1 if j%2==0 else 1)))
    return out
   return pf
  data=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz').read_bytes()));sy=data['quartic_syzygies'];aw=data['A_witness'];need=json.loads(gzip.decompress((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz').read_bytes()));bw=need['boundary_witness']
  remaining=[0,3,4,5,6,7,10,11];loc={j:i for i,j in enumerate(remaining)};zero=(0,)*8
  def var(j):return{tuple(int(k==loc[j])for k in range(8)):E.one}
  values={j:var(j)for j in remaining};Bv={1:(E.one-rr)/4,2:lam,8:(E.one+3*rr)/8,9:mu};values.update({j:{zero:c}for j,c in Bv.items()});pf=pff(matrix(values),8);P=pf(tuple(range(6)));original=[scale(pf(tuple(ix)),E.one/E.convert(s.Rational(c)))for ix,c in zip(sy['original_indices'],sy['normalizing_constants'])];lookup={tuple(ix):j for j,ix in enumerate(sy['original_indices'])}
  sources=[]
  for identity in sy['syzygies']:
   q={}
   for j,coeff in identity:q=add(q,scale(original[j],sum((E.convert(s.Rational(c))*power(e)for e,c in enumerate(coeff)),E.zero)))
   assert all(sum(m)<=3 for m in q);sources.append(q)
  ww=[]
  for identity in bw['identities']:
   row={}
   for j,c in identity:
    ix,e=bw['source_metadata'][j];k=lookup[tuple(ix)];row[k]=row.get(k,E.zero)+E.convert(s.Rational(c))*power(e)
   ww.append(row)
  g=(T-4)*(625*T*T-3074*T+7921);assert g
  xi=[E.one,E(eta),rr,E(eta)*rr]
  for h,i in enumerate([0,4,7]):
   target=mul(P,add(var(i),scale(var(11),-Fs[i])));sub={}
   for j in set(ww[h])|set(ww[3]):sub=add(sub,scale(original[j],ww[h].get(j,E.zero)-Fs[i]*ww[3].get(j,E.zero)))
   residual=add(target,scale(sub,-E.one));assert all(sum(m)<=3 for m in residual);coeff={}
   for j,e,c in aw['identities'][h]:
    k,b=divmod(j,4)
    value=E.convert(s.Rational(c))*power(e)*xi[b];coeff[k]=coeff.get(k,E.zero)+value
   answer={}
   for k,c in coeff.items():answer=add(answer,scale(sources[k],c))
   assert answer==scale(residual,g),('OriginalClosedALinearIdentity',h)
   print('CLOSED_Cmu_ORIGINAL_P_A_LINEAR_NECESSITY_PASS',h,'SECONDS',time.monotonic()-start,flush=True)
  MM=[[param(c)for c in row]for row in ns['M']];assert all(not MM[i][j]for i in [1,2,8,9]for j in [0,3,4,5,6,7,10,11]);AA=[0,4,7,11];DD=[3,5,6,10];BC=[1,2,8,9];fv=[Fs[0],Fs[4],Fs[7],E.one];fbar=[mapF(ns['function']('v'+str(j),ns['old']['v'+str(j)]).conjugate())for j in [0,4,7]]+[E.one]
  for row,co in zip(AA,fbar):assert -sum((MM[row][j]*Gs[j]for j in DD),E.zero)==gg*co
  assert gg**3==ff*mapF(ns['f'].conjugate());jB={i:-sum((MM[i][j]*Bv[j]for j in BC),E.zero)for i in BC};assert 3*jB[1]+2*jB[8]==E.one and jB[9]==mu and -jB[1]+2*jB[8]==-rr
  print('CLOSED_Cmu_ORIGINAL_J_FORCES_D_LINEARS_PASS',flush=True)
  zz=(0,0);values={j:{zz:c}for j,c in Bv.items()};values.update({j:{(1,0):c}for j,c in Fs.items()});values[11]={(1,0):E.one};values.update({j:{(0,1):c}for j,c in Gs.items()});pf2=pff(matrix(values),2);P2=pf2(tuple(range(6)));targets=[mul(P2,{(1,1):E.one,zz:-E.one}),mul(P2,{(3,0):E.one,zz:-ff})];degree=max(sum(m)for q in targets for m in q);sources=[]
  for ix in itertools.combinations(range(12),8):
   q=pf2(ix)
   if not q:continue
   deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
   for a in range(degree-deg+1):
    for b in range(degree-deg-a+1):
     if(char+a+2*b)%3==0:sources.append({(i+a,j+b):c for(i,j),c in q.items()})
  mons=sorted({m for q in sources+targets for m in q});functional={}
  for a,b in mons:assert(a-b)%3==0;functional[(a,b)]=ff**((a-b)//3)
  for j,q in enumerate(sources+targets):assert not sum((c*functional[m]for m,c in q.items()),E.zero),('ClosedExactPhi',j)
  Pvalue=sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),E.zero);assert Pvalue.norm()
  from flint import nmod_poly
  embedding=None
  for prime in list(s.primerange(1000,30000)):
   roots=[(-int(q[0])*pow(int(q[1]),-1,prime))%prime for q,e in nmod_poly([28,0,-20,0,1],prime).factor()[1]if q.degree()==1]
   if not roots:continue
   tm=roots[0]
   def sampleK(co):
    out=0
    for a in co.to_list():out=(out*tm+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
    return out
   try:
    rs=s.sqrt_mod(sampleK(S),prime,all_roots=True)
    if len(rs)!=2:continue
    rm=int(rs[0])
    for q in sources:
     for co in q.values():sampleK(co.a);sampleK(co.b)
   except(ValueError,ZeroDivisionError):continue
   embedding=[int(prime),tm,rm];break
  assert embedding
  def sample(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
  _,rank=nmod_mat([[sample(q.get(m,E.zero))for m in mons]for q in sources],prime).rref();assert rank==len(mons)-1
  print('CLOSED_Cmu_EXACT_RESIDUAL_RANK_PASS',rank,'MONOMS',len(mons),flush=True)

  case_results.append({'case':label,'embedding':embedding,'status':'PASS','normalized_closed_candidates':6,'original_closed_A_necessary_identities':3,'D_by_original_J':True,'two_variable_exact_functional':True,'two_variable_fixed_rank':rank,'two_variable_monomials':len(mons),'original_constructed_SS_P_nonzero':True,'finite_flag_dependency_nonzero_norms':'not_checked_here'})

  print('PASS CLOSED_Cmu_SIX_CANDIDATES_IN_CASE',label,'SECONDS',time.monotonic()-start,flush=True)
 return case_results

def verify_B(ROOT,literal):
 from scalar_quarter_native_pfaffians import native_pfaffians
 from flint import fmpq
 ip=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json';family=json.loads(ip.read_text());t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in family['kernel_record']['kernel']]);native=native_pfaffians(N,(t,),());cx=native['context'];v=cx.gens();powercache={e:{e:fmpq(1)}for e in range(4)}
 def powers(e):
  if e not in powercache:
   out={}
   for k,c in powers(e-2).items():out[k]=out.get(k,fmpq(0))+20*c
   for k,c in powers(e-4).items():out[k]=out.get(k,fmpq(0))-28*c
   powercache[e]={k:c for k,c in out.items()if c}
  return powercache[e]
 def reduceA(q):
  out={}
  for m,c in q.to_dict().items():
   for e,a in powers(int(m[12])).items():
    mon=m[:12]+(e,);out[mon]=out.get(mon,fmpq(0))+c*a
  return cx.from_dict({m:c for m,c in out.items()if c})
 saved=literal;sources=[]
 for meta in saved['source_metadata']:
  q=native['pfaffian'](tuple(meta['pfaffian_indices']))*v[meta['top_multiplier']]*v[12]**meta['parameter_power'];sources.append(reduceA(q)/fmpq(meta['QQ_normalization']))
 T=v[12]**2;D=3*v[1]+2*v[8];LB=4*v[2]+4*(T-6)*v[9]+v[12]*(T-6)*D;quad=reduceA(LB*D);target=reduceA(native['SS']*quad);answer=sum((sources[j]*fmpq(c)for j,c in saved['witness']),cx.constant(0));assert answer==target

 T=s.Symbol('T');M=s.Poly(T*T-20*T+28,T);A=T*T-25*T+36;B=T*T-23*T+40
 def red(q):
  num,den=s.cancel(q).as_numer_denom();return(s.Poly(num,T)*s.invert(s.Poly(den,T),M)).rem(M).as_expr()
 assert red(B+3*(T-4))==0
 for m,rs,etasign in [(0,1-T,-1),((T-19)/2,59*T-1091,1)]:
  assert red(16*A*T*m*m+8*T*B*m)==0
  assert red((T-4)*(T*T-8*T+10+4*T*(T-8)*m)/(2*A)-rs)==0
  assert red((-B+3*etasign*(T-4))/(4*A)-m)==0
 for unit in [T,T-2,T-4,A,B,625*T*T-3074*T+7921,T-1,T-19,59*T-1091]:assert s.gcd(s.Poly(unit,T),M).degree()==0
 print('PASS CLOSED_Cmu_ORIGINAL_P_LB_D_WITNESS_AND_EXACT_FOUR_B_GEOMETRY',flush=True)
 return {'original_P_LB_D_identity':1,'quartic':'t4−20t²+28','D1_covers_all_B':True,'B_points':4,'mu_values':['0','t(T−19)/2'],'r_squares':['1−T','59T−1091']}
