"""Exact QQ(i,sqrt2) growth obstruction for the two new pure-B rank6 tops."""
import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();K=s.QQ.algebraic_field(s.I,s.sqrt(2));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));theta=K.from_sympy(K.ext.as_expr());assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)))==0
data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());t=s.Symbol('t');p=1009;tp=439;im=469;tm=(im+tp)%p
def sample(co):
 out=0
 for a in co.to_list():out=(out*tm+int(a.numerator)*pow(int(a.denominator),-1,p))%p
 return out
assert sample(ii)==im and sample(tt)==tp
def param(expr):return sum((K.from_sympy(c)*tt**int(m[0])for m,c in s.Poly(expr,t,domain=s.QQ_I).terms()),K.zero)
N=[[param(s.sympify(c,locals={'t':t}))for c in row]for row in data['kernel_record']['kernel']];a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+t*b*c]],*[s.I*q for q in WEDGES]);Fr=[[(j,param(co))for j,co in enumerate(row)if co]for row in frame.tolist()];weights=[0,2,2,1]
def weight(word,degree):
 out=0
 for j in range(degree):out+=weights[word%4];word//=4
 return out%3
results=[]
for rr in [ii,-ii]:
 v=[K.zero]*12;v[1]=(K.one-rr)/4;v[2]=3*tt/4;v[8]=(K.one+3*rr)/8;v[9]=-tt/8;assert 3*v[1]+2*v[8]==K.one
 C=[[K.zero]*12 for j in range(12)]
 for row,(i,j)in zip(N,PAIRS):C[i][j]=sum((a*b for a,b in zip(row,v)),K.zero);C[j][i]=-C[i][j]
 @lru_cache(None)
 def pf(ix):
  if not ix:return K.one
  return sum((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),K.zero)
 P=pf(tuple(range(6)));assert P
 for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
 w=[sum((a*C[i][j]*b for i,a in Fr[row]for j,b in Fr[col]),K.zero)for row in range(16)for col in range(16)]
 assert all(w[RIGHT[j]]+ii*w[j]==K.zero for j in range(256));E,rank=nmod_mat([[sample(w[16*i+j])for j in range(16)]for i in range(16)],p).rref();assert rank==6;cols=[next(j for j in range(16)if E[k,j])for k in range(rank)];rel=[[w[16*i+j]for i in range(16)]for j in cols]
 assert nmod_mat([[sample(w[64*i+j])for j in range(64)]for i in range(4)],p).rank()==4
 for row in rel:assert len({weight(j,2)for j,co in enumerate(row)if co})==1
 regular={}
 def reg(co):
  key=tuple(str(a)for a in co.to_list())
  if key not in regular:
   out=[]
   for e in range(4):
    q=co*theta**e;vec=[fmpq(0)]*4
    for k,a in enumerate(reversed(q.to_list())):vec[k]=fmpq(int(a.numerator),int(a.denominator))
    out.append(vec)
   regular[key]=out
  return regular[key]
 H=[1,4,10];ranks=[]
 for degree in [3,4]:
  blocks=[[j for j in range(4**degree)if weight(j,degree)==c]for c in range(3)];lookup=[{word:j for j,word in enumerate(block)}for block in blocks];rows=[[],[],[]]
  for pos in range(degree-1):
   for left in range(4**pos):
    for right in range(4**(degree-pos-2)):
     for q in rel:
      entries=[((left*16+word)*4**(degree-pos-2)+right,reg(co))for word,co in enumerate(q)if co];char=weight(entries[0][0],degree);assert all(weight(word,degree)==char for word,co in entries)
      for e in range(4):
       row=[fmpq(0)]*(4*len(blocks[char]))
       for word,vec in entries:
        for k,a in enumerate(vec[e]):row[4*lookup[char][word]+k]=a
       rows[char].append(row)
  rranks=[]
  for char in range(3):
   mat=fmpq_mat(rows[char]);rankQQ=mat.rank();assert rankQQ%4==0;rranks.append(rankQQ//4)
  dim=4**degree-sum(rranks);H.append(dim);ranks.append({'degree':degree,'exact_QQ_regular_representation_block_ranks':[4*r for r in rranks],'exact_K_relation_rank':sum(rranks),'dimension':dim});print('EXACT_NUMBERFIELD_MACAULAY_GROWTH',str(K.to_sympy(rr)),degree,dim,'SECONDS',time.monotonic()-start,flush=True)
 assert H==[1,4,10,20,37]
 results.append({'r':str(K.to_sympy(rr)),'parameter':'sqrt2','v':[str(K.to_sympy(a))for a in v],'original_SS_P':str(K.to_sympy(P)),'original_border_pfaffians':15,'original_scalar_cyclic_coefficients':256,'outer_rank':4,'middle_rank':6,'exact_primal_H_through4':H,'ranks':ranks})
report={'status':'PASS','scope':'Two explicit rank6 scalar-cyclic tensors on T2 give actual quadratic algebras A4 dimension37 instead of35, hence excluded from AS4/HS4 target. Entireclosedfiber candidatecover remains pending.','field':'QQ(i,sqrt2), exact4dimensionalregularrepresentationoverQQ','results':results,'elapsed_seconds':time.monotonic()-start};Path('work/2424_binary_T2_extra_B_exact_growth.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS BOTH_T2_EXTRA_PURE_B_CANDIDATES_EXCLUDED_BY_EXACT_A4_37',time.monotonic()-start,flush=True)
