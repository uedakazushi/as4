from pathlib import Path
import json,sympy as s
from itertools import combinations
from sympy.polys.matrices import DomainMatrix as DM
p=Path('research_inputs/scalar_quarter_finite_three_simple_full_flag_special_filtration.json');r=json.loads(p.read_text());K=s.QQ_I;points=[s.Matrix([s.expand(s.sympify(co))for co in pp])for pp in r['points']];rows=[DM.from_Matrix(pp.T).convert_to(K)for pp in points]
def key(M):
 E,piv=M.rref();return tuple(tuple(row)for row in E.extract(range(len(piv)),range(M.shape[1])).to_list())
subsets={0:()}
for j,S in r['subspaces'].items():
 M=DM.from_Matrix(s.Matrix([[s.expand(s.sympify(co))for co in row]for row in S])).convert_to(K);kk=key(M)
 for sub in combinations(range(len(points)),len(S)):
  W=rows[sub[0]]
  for k in sub[1:]:W=W.vstack(rows[k])
  if key(W)==kk:subsets[int(j)]=sub;break
 assert int(j)in subsets
print(subsets);r['point_subsets']=subsets;p.write_text(json.dumps(r,indent=2)+'\n')
