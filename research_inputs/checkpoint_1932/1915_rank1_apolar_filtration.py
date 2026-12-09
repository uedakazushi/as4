import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product
from pathlib import Path
from functools import lru_cache
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
rec=json.load(open('work/1896_balanced_rank1_sample.json'));D=reconstruct([s.sympify(q,locals=dict(zip(['a','b','c','d'],Y))) for q in rec['quadrics']]);vals={0:1,1:1,8:1,11:-1};C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix([vals.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
w=list((D['frame']*C*D['frame'].T).applyfunc(s.expand));coords={0:s.eye(1)};words={0:[0]};dims=[1]
def basis(M):
 if M.rows==0:return s.zeros(0,M.cols)
 rows=list(M.T.rref()[1]);return M[rows,:]
def ann(M):
 v=M.nullspace();return s.Matrix.hstack(*v) if v else s.zeros(M.cols,0)
for n in range(1,5):
 flat=s.Matrix(4**n,4**(4-n),w);rows=list(flat.T.rref()[1]);B=flat[rows,:];cols=list(B.rref()[1]);coords[n]=(flat[:,cols]*B[:,cols].inv()).applyfunc(s.expand);assert (coords[n]*B-flat).applyfunc(s.expand)==s.zeros(*flat.shape);words[n]=rows;dims.append(len(rows))
print('DIMS',dims,flush=True);assert dims==[1,4,6,4,1]
@lru_cache(None)
def mul(n,j):return s.Matrix([list(coords[n+1][4*word+j,:]) for word in words[n]])
ideals={0:{n:s.zeros(0,dims[n]) for n in range(5)}}
for mask in range(1,16):
 ideals[mask]={0:s.zeros(0,1)}
 for n in range(1,5):ideals[mask][n]=basis(s.Matrix.vstack(*[mul(n-1,j) for j in range(4) if mask>>j&1]))
edges={mask:[] for mask in range(1,16)}
for mask in range(1,16):
 for j in range(4):
  if not(mask>>j&1):continue
  small=mask^(1<<j);eqs=[mul(n,j)*ann(ideals[small][n+1]) for n in range(4)];colon1=basis(ann(eqs[1].T).T)
  targets=[m for m in range(16) if ideals[m][1].rows==colon1.rows and (ideals[m][1]*eqs[1]).is_zero_matrix]
  for target in targets:
   if not all(ideals[target][n].rows==dims[n]-eqs[n].rank() and (ideals[target][n]*eqs[n]).is_zero_matrix for n in range(4)):continue
   if ideals[target][4].rows!=1:continue
   edges[mask].append([small,j,target])
valid=set(range(16))
while True:
 bad={mask for mask in valid if mask and not any(sm in valid and ta in valid for sm,j,ta in edges[mask])}
 if not bad:break
 valid-=bad
print('VALID_COORDINATE_FILTRATION',sorted(valid),flush=True);print('EDGES',edges,flush=True)
Path('work/1915_rank1_apolar_filtration.json').write_text(json.dumps({'dims':dims,'valid':sorted(valid),'edges':edges},indent=2)+'\n')
