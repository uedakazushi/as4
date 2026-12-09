"""Exact A0 original cubic seeds and residual two-variable candidate cover; AD witnesses separate."""
import sys,json,gzip,runpy,time,itertools
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});K=s.QQ.algebraic_field(s.sqrt(13),s.sqrt(37));theta=K.from_sympy(K.ext.as_expr());tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);T=tt*tt;limits=json.loads(Path('work/2471_binary_A0_exact_gauge_limits.json').read_text());results=[]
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
 MM=[[param(c)for c in row]for row in ns['M']];jv=[-sum((KA(c)*v[j]for j,c in enumerate(row)),KA.zero)for row in MM];assert 3*jv[1]+2*jv[8]==(KA.one if sign=='D1'else KA.zero)and jv[9]==KA(Bv[9])and-jv[1]+2*jv[8]==KA(-rr)
 if not quad:assert not jv[11]
 results.append({'chart':sign,'status':'PASS','quadratic_r':quad,'residual_rank':rank,'residual_monomials':len(mons),'cubic_original_border_Pfaffians':15,'P_unit_all_cubic_roots':True,'full_J_to_other_r':True,'J_partner_A11_zero':not bool(jv[11]),'constructed_candidates_per_eta_with_J':6});Path('work/2473_binary_A0_exact_candidate_cover.json').write_text(json.dumps({'scope':'Exact rank6 candidatecover/sufficiency conditional on companion2458ADwitnesses. No AS claim yet. OneTroot;QQconjugationcoversPfdataotherroots.','cases':results,'seconds':time.monotonic()-start},indent=2)+'\n');print('PASS A0_EXACT_SIX_TOPS_PER_ETA_INCLUDING_J_GAUGE_POLE',sign,'SECONDS',time.monotonic()-start,flush=True)
