"""Exact original constant Pf witnesses on both K0 good-gauge branches."""
import sys,json,gzip,time,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();K=s.QQ.algebraic_field(s.sqrt(209),s.I*s.sqrt(86));theta=K.from_sympy(K.ext.as_expr());tt=K.from_sympy((3*s.sqrt(209)+2*s.I*s.sqrt(86))/25);eta0=K.from_sympy((-33*s.sqrt(209)+378*s.I*s.sqrt(86))/625);t=s.Symbol('t');T=tt*tt;AA=[0,4,7,11];DD=[3,5,6,10];remaining=sorted(AA+DD);zero=(0,)*8;loc={j:k for k,j in enumerate(remaining)};fw=[5,1,0,3,2,4,5,2,1,1,0,3];family=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());limits=json.loads(Path('work/2457_binary_K0_removable_F_limits.json').read_text());records=[]
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
def decodeK(co):return sum((K.convert(s.Rational(c))*theta**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
for record in [c for c in limits['results']if c['F_limits_all_removable']]:
 sign=record['eta_sign'];eta=sign*eta0;S=decodeK(record['r_square']);quad=record['r']=='quadratic_generator';E=NativeQuadraticFunctionField(Adapter(),S)if quad else Adapter();rr=E.generator if quad else K.from_sympy(s.sympify(record['r']));mu=(-tt*(T*T-23*T+40)+6*eta)/(4*(T*T-25*T+36));lam=-(T-6)*(mu+tt/4)
 def decode(co):return NativeQuadraticFraction(E,decodeK(co['a']),decodeK(co['b']))if quad else decodeK(co['a'])
 Fs={int(j):decode(co)for j,co in record['F_limits'].items()};Gs={int(j):decode(co)for j,co in record['G_values'].items()};ff=decode(record['f']);assert ff and Gs[10]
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
 values={j:{tuple(int(k==loc[j])for k in range(8)):E.one}for j in remaining};values.update({1:{zero:(E.one-rr)/4},2:{zero:E(lam)},8:{zero:(E.one+3*rr)/8},9:{zero:E(mu)}});C=[[{}for j in range(12)]for i in range(12)]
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
 P=pf(tuple(range(6)));dim=8 if quad else 4;basis=[E(theta**j)for j in range(4)]+([rr*E(theta**j)for j in range(4)]if quad else[])
 def vec(co):
  components=[co.a,co.b]if quad else[co];out=[]
  for c in components:
   vv=[fmpq(0)]*4
   for k,a in enumerate(reversed(c.to_list())):vv[k]=fmpq(int(a.numerator),int(a.denominator))
   out.extend(vv)
  return out
 rrreport={'eta_sign':sign,'quadratic_r':quad,'field_degree':dim,'blocks':[]};records.append(rrreport)
 for char,block,free,ratios in [(0,[0,4,7],11,Fs),(1,[3,5,6],10,{j:Gs[j]/Gs[10]for j in [3,5,6]})]:
  indices=[ix for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==char];sources=[pf(ix)for ix in indices];targets=[mul(P,add(values[j],scale(values[free],-ratios[j])))for j in block];mons=sorted({m for q in sources+targets for m in q});mi={m:j for j,m in enumerate(mons)};memo={}
  def regular(co):
   key=tuple(map(str,vec(co)))
   if key not in memo:memo[key]=[vec(co*b)for b in basis]
   return memo[key]
  def row(q,e=0):
   out=[fmpq(0)]*(len(mons)*dim)
   for m,c in q.items():out[dim*mi[m]:dim*mi[m]+dim]=regular(c)[e]
   return out
  rows=[row(q,e)for q in sources for e in range(dim)];trows=[row(q)for q in targets];expected=135*dim;prime=1009
  while True:
   try:
    mod=lambda a:int(a.numerator)*pow(int(a.denominator),-1,prime)%prime
    MM=nmod_mat([[mod(a)for a in q]for q in rows],prime);R,rank=MM.rref()
    if rank==expected:break
   except(ValueError,ZeroDivisionError):pass
   prime=int(s.nextprime(prime))
  cols=[next(j for j in range(R.ncols())if R[k,j])for k in range(rank)];del R,MM;RT,rank2=nmod_mat([[mod(q[c])for c in cols]for q in rows],prime).transpose().rref();assert rank2==rank;selected=[next(j for j in range(RT.ncols())if RT[k,j])for k in range(rank)];del RT
  print('K0_EXACT_AD_QQ_MATRIX',sign,'CHAR',char,'DEGREE',dim,len(rows),len(rows[0]),'RANK',rank,'SECONDS',time.monotonic()-start,flush=True)
  QB=fmpq_mat([[rows[j][c]for c in cols]for j in selected]).transpose();QT=fmpq_mat([[q[c]for c in cols]for q in trows]).transpose();sol=QB.solve(QT,algorithm='dixon');assert QB*sol==QT;witnesses=[]
  for h,coordinate in enumerate(block):
   coefs={}
   for k,j in enumerate(selected):
    c=sol[k,h]
    if c:
     index,e=divmod(j,dim);coefs[index]=coefs.get(index,E.zero)+E(K.convert(s.Rational(str(c))))*basis[e]
   answer={}
   for j,c in coefs.items():answer=add(answer,scale(sources[j],c))
   assert answer==targets[h],('OriginalFullCoefficientADIdentity',sign,char,coordinate)
   witnesses.append([[j,list(map(str,vec(c)))]for j,c in coefs.items()if c]);print('K0_EXACT_ORIGINAL_AD_IDENTITY_PASS',sign,coordinate,'SECONDS',time.monotonic()-start,flush=True)
  rrreport['blocks'].append({'character':char,'coordinate_indices':block,'free_coordinate':free,'source_indices':indices,'witnesses_QQ_regular_basis_coefficients':witnesses,'selected_QQ_rank':rank,'prime_for_pivots_only':prime});Path('work/2458_binary_K0_exact_AD_necessities.json.gz').write_bytes(gzip.compress(json.dumps({'status':'PARTIAL'if len(records)<2 or any(len(c['blocks'])<2 for c in records)else'PASS','scope':'Exact original P*(Ai−FiA11) and P*(Dj−Gj/G10 D10) constant Pf witnesses on K0goodgauges. No fullcover or AS claim yet.','cases':records,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0))
print('PASS BOTH_K0_GOOD_GAUGE_EXACT_ORIGINAL_AD_NECESSITIES',time.monotonic()-start,flush=True)
