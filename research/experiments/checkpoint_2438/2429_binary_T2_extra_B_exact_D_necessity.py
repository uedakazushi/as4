"""Exact original Pf identities forcing all D coordinates zero above the extra B points."""
import sys,json,time,itertools,gzip
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();K=s.QQ.algebraic_field(s.I,s.sqrt(2));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));theta=K.from_sympy(K.ext.as_expr());t=s.Symbol('t');data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());remaining=[0,3,4,5,6,7,10,11];loc={j:k for k,j in enumerate(remaining)};zero=(0,)*8

def add(a,b):
 out=dict(a)
 for m,c in b.items():
  cc=out.get(m,K.zero)+c
  if cc:out[m]=cc
  elif m in out:del out[m]
 return out
def scale(a,c):return {m:v*c for m,v in a.items()if v*c}
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,K.zero)+ca*cb
   if cc:out[m]=cc
   elif m in out:del out[m]
 return out
values={j:{tuple(int(k==loc[j])for k in range(8)):K.one}for j in remaining};Bv={1:(K.one-ii)/4,2:3*tt/4,8:(K.one+3*ii)/8,9:-tt/8};values.update({j:{zero:c}for j,c in Bv.items()});C=[[{}for j in range(12)]for i in range(12)]
def param(co):return sum((K.convert(a)*tt**int(m[0])for m,a in s.Poly(s.sympify(co,locals={'t':t}),t,domain=s.QQ).terms()),K.zero)
for row,(i,j)in zip(data['kernel_record']['kernel'],PAIRS):
 q={}
 for k,co in enumerate(row):
  a=param(co)
  if a:q=add(q,scale(values[k],a))
 C[i][j]=q;C[j][i]=scale(q,-K.one)
@lru_cache(None)
def pf(ix):
 if not ix:return {zero:K.one}
 if len(ix)==2:return C[ix[0]][ix[1]]
 out={}
 for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K.convert(-1 if j%2==0 else 1)))
 return out
fw=[5,1,0,3,2,4,5,2,1,1,0,3];indices=[ix for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==1];sources=[pf(ix)for ix in indices];P=pf(tuple(range(6)));targets=[mul(P,values[j])for j in [3,5,6,10]];mons=sorted({m for q in sources+targets for m in q});lookup={m:j for j,m in enumerate(mons)}
def vec(co):
 out=[fmpq(0)]*4
 for k,a in enumerate(reversed(co.to_list())):out[k]=fmpq(int(a.numerator),int(a.denominator))
 return out
def row(q,e=0):
 out=[fmpq(0)]*(len(mons)*4)
 for m,c in q.items():out[4*lookup[m]:4*lookup[m]+4]=vec(c*theta**e)
 return out
rows=[row(q,e)for q in sources for e in range(4)];targetrows=[row(q)for q in targets];prime=1009
mod=lambda a:int(a.numerator)*pow(int(a.denominator),-1,prime)%prime
E,rank=nmod_mat([[mod(a)for a in q]for q in rows],prime).rref();cols=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E
ET,rank2=nmod_mat([[mod(q[j])for j in cols]for q in rows],prime).transpose().rref();assert rank2==rank;selected=[next(j for j in range(ET.ncols())if ET[k,j])for k in range(rank)];del ET
print('EXTRA_B_EXACT_QQ_REGULAR_REPRESENTATION',len(rows),len(rows[0]),'SELECTED_RANK',rank,'SECONDS',time.monotonic()-start,flush=True)
QB=fmpq_mat([[rows[j][c]for c in cols]for j in selected]).transpose();QT=fmpq_mat([[q[c]for c in cols]for q in targetrows]).transpose();sol=QB.solve(QT,algorithm='dixon');assert QB*sol==QT
witnesses=[]
for h in range(4):
 coeff={}
 for k,j in enumerate(selected):
  c=sol[k,h]
  if c:
   source,e=divmod(j,4);coeff[source]=coeff.get(source,K.zero)+K.convert(s.Rational(str(c)))*theta**e
 answer={}
 for j,c in coeff.items():answer=add(answer,scale(sources[j],c))
 assert answer==targets[h],('OriginalAllMonomialExactIdentity',h)
 witnesses.append([[j,[str(a)for a in c.to_list()]]for j,c in coeff.items()if c]);print('EXTRA_B_ORIGINAL_P_TIMES_D_ZERO_IDENTITY_PASS',[3,5,6,10][h],'SECONDS',time.monotonic()-start,flush=True)
report={'status':'PASS','scope':'Exact QQ(i,sqrt2) original165Pf8 constant witnesses P*D_i for all4 D coordinates above extra B with r=i; conjugating i gives r=-i. Together with A-block witnesses all eight A/D coordinates vanish.','field':'QQ(i,sqrt2), primitive theta=i+sqrt2','original_indices':indices,'D_indices':[3,5,6,10],'witnesses_theta_descending_coefficients':witnesses,'regular_representation_QQ_rank':rank,'elapsed_seconds':time.monotonic()-start};Path('work/2429_binary_T2_extra_B_exact_D_necessity.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS EXTRA_B_ALL_D_FORCED_ZERO_ORIGINAL_QQ_IDENTITIES',time.monotonic()-start,flush=True)
