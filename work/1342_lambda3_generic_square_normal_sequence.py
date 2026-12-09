import sys,json,sympy as s
from pathlib import Path
from itertools import permutations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from exact_multivariate_hilbert import hilbert,quotient
rec=json.loads(Path('work/1328_lambda3_rational_generic_sample_report.json').read_text());R=s.Matrix([[s.sympify(c)for c in row]for row in rec['relations']]);K=s.QQ_I;relations=[[(j//4,j%4,K.from_sympy(R[j,k]))for j in range(16)if R[j,k]!=0]for k in range(6)];square=[[(j,j,K.one)]for j in range(4)];dims,stages=hilbert(relations+square,K,5);print('SQUARE_QUOTIENT_HILBERT',dims,flush=True)
@lru_cache(None)
def cubic(prefix):
 rel=relations+[square[j]for j in prefix];data={}
 for k in range(4):
  for ell,row in enumerate(rel):
   for side in range(2):
    rr={}
    for a,b,co in row:
     word=16*k+4*a+b if side==0 else 16*a+4*b+k;rr[word]=rr.get(word,K.zero)+co
    data[len(data)]=rr
 coord,free,piv=quotient(data,64,K);return coord,len(free)
def normal(prefix,j):
 coord,dim=cubic(tuple(sorted(prefix)));L=[];RR=[]
 for k in range(4):
  l=[K.zero]*dim;rr=[K.zero]*dim
  for col,co in coord[16*k+5*j].items():l[col]=co
  for col,co in coord[20*j+k].items():rr[col]=co
  L.append(l);RR.append(rr)
 ML=DM(L,(4,dim),K);MR=DM(RR,(4,dim),K);return ML.rank()==MR.rank()==ML.vstack(MR).rank()==4
found=[];edges={}
for prefixsize in range(4):
 from itertools import combinations
 for prefix in combinations(range(4),prefixsize):
  vals=[j for j in range(4)if j not in prefix and normal(prefix,j)];edges[str(prefix)]=vals
for p in permutations(range(4)):
 if all(p[k]in edges[str(tuple(sorted(p[:k])))]for k in range(4)):found.append(p)
print('NORMALIZING_SQUARE_ORDERS',found,'INITIAL',edges['()'],flush=True);Path('work/1342_lambda3_generic_square_normal_sequence_report.json').write_text(json.dumps({'scope':'OneQQIsampleq2s3only;notallquadraticnormals.','square_quotient_H':dims,'normalizing_orders':found,'edges':edges},indent=2)+'\n')
