"""Exact original constant Pf witnesses on both A0 good-gauge branches."""
import sys,json,gzip,time,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from scalar_quarter_fixed_projection_kernel import PAIRS

def verify_AD(ROOT,literal):
 start=time.monotonic()
 K=s.QQ.algebraic_field(s.sqrt(13),s.sqrt(37));theta=K.from_sympy(K.ext.as_expr());tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);t=s.Symbol('t');T=tt*tt;AA=[0,4,7,11];DD=[3,5,6,10];remaining=sorted(AA+DD);zero=(0,)*8;loc={j:k for k,j in enumerate(remaining)};fw=[5,1,0,3,2,4,5,2,1,1,0,3];family=json.loads((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());limits=literal['limits'];records=[]
 class Adapter:
  zero=K.zero;one=K.one
  def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
 def decodeK(co):return sum((K.convert(s.Rational(c))*theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
 for record in limits['cases']:
  sign=record['chart'];S=decodeK(record['r_square']);quad=True;E=NativeQuadraticFunctionField(Adapter(),S);rr=E.generator
  def decode(co):return NativeQuadraticFraction(E,decodeK(co['a']),decodeK(co['b']))if quad else decodeK(co['a'])
  Fs={int(j):decode(co)for j,co in record['F'].items()};Gs={int(j):decode(co)for j,co in record['G'].items()};ff=decode(record['f']);assert ff and Gs[10]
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
    cc=v*c
    if cc:out[m]=cc
   return out
  def mul(a,b):
   out={}
   for ma,ca in a.items():
    for mb,cb in b.items():
     m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,E.zero)+ca*cb
     if cc:out[m]=cc
     elif m in out:del out[m]
   return out
  values={j:{tuple(int(k==loc[j])for k in range(8)):E.one}for j in remaining};values.update({int(j):{zero:decode(c)}for j,c in record['B'].items()});C=[[{}for j in range(12)]for i in range(12)]
  def param(co):return E(sum((K.convert(a)*tt**int(m[0])for m,a in s.Poly(s.sympify(co,locals={'t':t}),t,domain=s.QQ).terms()),K.zero))
  for row,(i,j)in zip(family['kernel_record']['kernel'],PAIRS):
   q={}
   for k,co in enumerate(row):
    a=param(co)
    if a:q=add(q,scale(values[k],a))
   C[i][j]=q;C[j][i]=scale(q,-E.one)
  @lru_cache(None)
  def pf(ix):
   if not ix:return {zero:E.one}
   if len(ix)==2:return C[ix[0]][ix[1]]
   out={}
   for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),E(-1 if j%2==0 else 1)))
   return out

  P=pf(tuple(range(6)));dim=8 if quad else 4;basis=[E(theta**j)for j in range(4)]+([rr*E(theta**j)for j in range(4)]if quad else[]);saved=next(c for c in literal['AD']['cases']if c['chart']==sign);verified=0
  for char,block,free,ratios in [(0,[0,4,7],11,Fs),(1,[3,5,6],10,{j:Gs[j]/Gs[10]for j in [3,5,6]})]:
   witness=next(c for c in saved['blocks']if c['character']==char);assert witness['coordinate_indices']==block and witness['free_coordinate']==free
   indices=[ix for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==char];assert indices==list(map(tuple,witness['source_indices']));sources=[pf(ix)for ix in indices]
   for h,j in enumerate(block):
    target=mul(P,add(values[j],scale(values[free],-ratios[j])));answer={}
    for index,co in witness['witnesses_QQ_regular_basis_coefficients'][h]:
     assert len(co)==dim;c=sum((E(K.convert(s.Rational(a)))*b for a,b in zip(co,basis)),E.zero);answer=add(answer,scale(sources[index],c))
    assert answer==target,('AllOriginalA0ADPolynomialCoefficients',sign,j);verified+=1
  print('PASS A0_ORIGINAL_SIX_AD_WITNESS_IDENTITIES',sign,flush=True);records.append({'chart':sign,'original_AD_identities':verified,'field_degree':dim})
 return records

def verify_cover(ns,ROOT,literal):
 start=time.monotonic()
 K=s.QQ.algebraic_field(s.sqrt(13),s.sqrt(37));theta=K.from_sympy(K.ext.as_expr());tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);T=tt*tt;limits=literal['limits'];results=[]
 class Adapter:
  zero=K.zero;one=K.one
  def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
 def dk(co):return sum((K.convert(s.Rational(c))*theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
 for record in limits['cases']:
  sign=record['chart'];S=dk(record['r_square']);quad=True;E=NativeQuadraticFunctionField(Adapter(),S);rr=E.generator
  def decode(co):return NativeQuadraticFraction(E,dk(co['a']),dk(co['b']))if quad else dk(co['a'])
  Fs={int(j):decode(c)for j,c in record['F'].items()};Gs={int(j):decode(c)for j,c in record['G'].items()};ff=decode(record['f']);Bv={int(j):decode(c)for j,c in record['B'].items()}
  def add(a,b):
   out=dict(a)
   for m,c in b.items():
    cc=out.get(m,E.zero)+c
    if cc:out[m]=cc
    elif m in out:del out[m]
   return out
  def scale(a,c):return {m:v*c for m,v in a.items()if v*c}
  def mul(a,b):
   out={}
   for ma,ca in a.items():
    for mb,cb in b.items():
     m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,E.zero)+ca*cb
     if cc:out[m]=cc
     elif m in out:del out[m]
   return out
  def param(co):return E(sum((K.convert(c)*tt**int(m[0])for m,c in s.Poly(co,ns['t'],domain=s.QQ).terms()),K.zero))
  N=[[param(c)for c in row]for row in ns['N']]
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
    if not ix:return {zero:E.one}
    if len(ix)==2:return C[ix[0]][ix[1]]
    out={}
    for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),E(-1 if j%2==0 else 1)))
    return out
   return pf
  zz=(0,0);values={j:{zz:c}for j,c in Bv.items()};values.update({j:{(1,0):c}for j,c in Fs.items()});values[11]={(1,0):E.one};values.update({j:{(0,1):c}for j,c in Gs.items()});pf2=pff(matrix(values),2);P2=pf2(tuple(range(6)));targets=[mul(P2,{(1,1):E.one,zz:-E.one}),mul(P2,{(3,0):E.one,zz:-ff})];degree=max(sum(m)for q in targets for m in q);sources=[]
  for ix in itertools.combinations(range(12),8):
   q=pf2(ix)
   if not q:continue
   deg=max(map(sum,q));char=next(iter((a+2*b)%3 for a,b in q));assert all((a+2*b)%3==char for a,b in q)
   for a in range(degree-deg+1):
    for b in range(degree-deg-a+1):
     if(char+a+2*b)%3==0:sources.append({(i+a,j+b):c for(i,j),c in q.items()})
  mons=sorted({m for q in sources+targets for m in q})
  for j,q in enumerate(sources+targets):assert not sum((c*ff**((a-b)//3)for(a,b),c in q.items()),E.zero),('OriginalExactPhi',j)
  Pphi=sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),E.zero);assert Pphi and(not quad or Pphi.norm())
  prime=1481;tm=1383;rm=173 if sign=='D1'else 238
  def sk(co):
   out=0
   for a in co.to_list():out=(out*tm+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  def sample(co):return(sk(co.a)+rm*sk(co.b))%prime if quad else sk(co)
  rank=nmod_mat([[sample(q.get(m,E.zero))for m in mons]for q in sources],prime).rank();assert rank==len(mons)-1
  print('A0_EXACT_ORIGINAL_RESIDUAL_COVER',sign,'RANK',rank,'MONOMS',len(mons),flush=True)
  KA=ns['CubicAlgebra'](E,ff);z=KA.generator;zinv=(z**2)*KA(E.one/ff);v=[KA.zero]*12
  for j,c in Bv.items():v[j]=KA(c)
  for j,c in Fs.items():v[j]=z*KA(c)
  for j,c in Gs.items():v[j]=zinv*KA(c)
  v[11]=z;C=[[KA.zero]*12 for j in range(12)]
  for row,(i,j)in zip(N,ns['PAIRS']):C[i][j]=sum((KA(c)*v for c,v in zip(row,v)),KA.zero);C[j][i]=-C[i][j]
  @lru_cache(None)
  def seedpf(ix):
   if not ix:return KA.one
   return sum((C[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),KA.zero)
  PP=seedpf(tuple(range(6)))
  for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
  mat=[(PP*z**j).co for j in range(3)];det=E.zero
  for perm in itertools.permutations(range(3)):
   term=E((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
   for a,b in enumerate(perm):term*=mat[a][b]
   det+=term
  assert det and(not quad or det.norm())
  MM=[[param(c)for c in row]for row in ns['M']];assert all(not MM[i][j]for i in [1,2,8,9]for j in [0,3,4,5,6,7,10,11]);jv=[-sum((KA(c)*v[j]for j,c in enumerate(row)),KA.zero)for row in MM];assert 3*jv[1]+2*jv[8]==(KA.one if sign=='D1'else KA.zero)and jv[9]==KA(Bv[9])and-jv[1]+2*jv[8]==KA(-rr)
  if not quad:assert not jv[11]
  results.append({'chart':sign,'status':'PASS','quadratic_r':quad,'residual_rank':rank,'residual_monomials':len(mons),'cubic_original_border_Pfaffians':15,'P_unit_all_cubic_roots':True,'full_J_to_other_r':True,'J_partner_A11_zero':not bool(jv[11]),'constructed_candidates_per_eta_with_J':6});print('PASS A0_EXACT_SIX_TOPS_PER_ETA_INCLUDING_J_GAUGE_POLE',sign,'SECONDS',time.monotonic()-start,flush=True)

 return results

def verify_B(ROOT,literal):
 from scalar_quarter_native_pfaffians import native_pfaffians
 from flint import fmpq
 ip=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json';family=json.loads(ip.read_text());t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in family['kernel_record']['kernel']]);native=native_pfaffians(N,(t,),());cx=native['context'];v=cx.gens();powercache={e:{e:fmpq(1)}for e in range(4)}
 def powers(e):
  if e not in powercache:
   out={}
   for k,c in powers(e-2).items():out[k]=out.get(k,fmpq(0))+25*c
   for k,c in powers(e-4).items():out[k]=out.get(k,fmpq(0))-36*c
   powercache[e]={k:c for k,c in out.items()if c}
  return powercache[e]
 def reduceA(q):
  out={}
  for m,c in q.to_dict().items():
   for e,a in powers(int(m[12])).items():
    mon=m[:12]+(e,);out[mon]=out.get(mon,fmpq(0))+c*a
  return cx.from_dict({m:c for m,c in out.items()if c})
 saved=literal['new_B_quad'];sources=[]
 for meta in saved['source_metadata']:
  q=native['pfaffian'](tuple(meta['pfaffian_indices']))*v[meta['top_multiplier']]*v[12]**meta['parameter_power'];sources.append(reduceA(q)/fmpq(meta['QQ_normalization']))
 T=v[12]**2;D=3*v[1]+2*v[8];ell=2*v[8]-v[1];mu=v[9];B=T*T-23*T+40;quad=reduceA(B*ell**2+4*(T-4)*(T-8)*mu**2-(T-4)**3*D**2/4);target=reduceA(native['SS']*quad);answer=sum((sources[j]*fmpq(c)for j,c in saved['witness']),cx.constant(0));assert answer==target
 # Exact finite-chart formulas and units, independent of their discovery.
 T=s.Symbol('T');A=T*T-25*T+36;B=T*T-23*T+40;C=(T-1)*(T*T-20*T+28);mod=s.Poly(A,T)
 def red(q):
  num,den=s.cancel(q).as_numer_denom();return(s.Poly(num,T)*s.invert(s.Poly(den,T),mod)).rem(mod).as_expr()
 m=(29-17*T)/1440;assert red(8*T*B*m+C)==0
 assert red(((T-4)**3/4-4*(T-4)*(T-8)*T*m*m)/B-(T-97)/180)==0
 assert red(-4*(T-4)*(T-8)/B+2*(T+12)/3)==0
 for unit in [T,T-2,T-4,B,C,T-97,T+12]:assert s.gcd(s.Poly(unit,T),mod).degree()==0
 print('PASS A0_NEW_ORIGINAL_B_QUAD_WITHOUT_A_MULTIPLIER_AND_BOTH_CHART_GEOMETRY',flush=True)
 return {'new_original_P_times_B_quad_identity':1,'A_multiplier':False,'D1_B_points':2,'D0_mu1_B_points':2,'D1_mu':'t(29−17T)/1440','D1_r_square':'(T−97)/180','mu1_r_square':'−2(T+12)/3'}
