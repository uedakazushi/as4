from pathlib import Path
import json,sys,time
from flint import nmod_mat
sys.path.insert(0,'code');from apolar_native_quadratic_filtration import certify
exec(compile(Path('work/4035_t_axis_GF_point_scheme.py').read_text().split("ctx=nmod_mpoly_ctx")[0],'GF_setup','exec'))
R=[[int(c)for c in row]for row in R]
disc=json.load(open('work/4037_t_axis_nil_colon_cycle.json'));points=disc['nilpoints'][:];psi=disc['point_candidates'][0]
def null1(rows):
 A,rank=nmod_mat(rows,p).rref();assert rank==3;pivs=[next(j for j in range(4)if A[i,j])for i in range(rank)];j=next(j for j in range(4)if j not in pivs);v=[0]*4;v[j]=1
 for i,k in enumerate(pivs):v[k]=-int(A[i,j])%p
 assert v[0];v=[x*pow(v[0],-1,p)%p for x in v];assert all(sum(a*b for a,b in zip(v,row))%p==0 for row in rows);return v
for j in range(4):
 points.append(psi);psi=null1([[sum(R[4*i+k][col]*psi[k]for k in range(4))%p for i in range(4)]for col in range(6)])
assert psi==points[2] and len({tuple(q)for q in points})==6
class Mod(int):
 def __new__(cls,v=0):return int.__new__(cls,int(v)%p)
 def __add__(a,b):return Mod(int(a)+int(b))
 __radd__=__add__
 def __sub__(a,b):return Mod(int(a)-int(b))
 def __rsub__(a,b):return Mod(int(b)-int(a))
 def __mul__(a,b):return Mod(int(a)*int(b))
 __rmul__=__mul__
 def __truediv__(a,b):return Mod(int(a)*pow(int(b),-1,p))
 def __rtruediv__(a,b):return Mod(int(b)*pow(int(a),-1,p))
 def __neg__(a):return Mod(-int(a))
 def __pow__(a,b):return Mod(pow(int(a),b,p))
 def norm(a):return a
class Field:
 zero=Mod(0);one=Mod(1)
 def __call__(self,v):return Mod(v)
F=Field();W=(nmod_mat(R,p)*nmod_mat(frame,p).transpose()).tolist();wd=[Mod(c)for row in W for c in row];points=[[Mod(c)for c in row]for row in points]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
result=certify(wd,F,int,p,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');print('GF_ONLY_FILTRATION_PASS',p,'POINTS',points,'NORMS',len(norms),flush=True);report={'status':'GF_ONLY_NOT_CHARACTERISTIC_ZERO_PROOF','points':points,'filtration':result,'norm_count':len(norms)};Path('work/4038_t_axis_GF_filtration.json').write_text(json.dumps(report,indent=2)+'\n')
