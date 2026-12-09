import sys,json
from pathlib import Path
sys.path.insert(0,str(Path('code').resolve()))
import sympy as s
from itertools import product
from verify_scalar_large_commutators import volume,S,K
Omega=volume();I=s.eye(4);SM=s.Matrix.hstack(*S);KM=s.Matrix.hstack(*K);Z=SM.row_join(KM);ZI=Z.inv()
def tensor(T):
 out=s.zeros(256,1)
 for j in range(4):
  mats=[I]*4;mats[j]=T;out+=s.I**j*s.kronecker_product(*mats)*Omega
 return out
reports=[]
for name,T in [('semisimple31',s.diag(0,0,0,1)),('Jordan21_on_triple',s.Matrix([[0,1,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,1]])),('Jordan3_on_triple',s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,0],[0,0,0,1]])),('nilpotent4',s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,1],[0,0,0,0]])),('nilpotent31',s.Matrix([[0,1,0,0],[0,0,1,0],[0,0,0,0],[0,0,0,0]])),('nilpotent22',s.Matrix([[0,1,0,0],[0,0,0,0],[0,0,0,1],[0,0,0,0]])),('nilpotent211',s.Matrix([[0,1,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]]))]:
 w=tensor(T);F=s.Matrix(16,16,list(w));B=ZI*F*ZI.T
 assert B[:10,:10]==s.zeros(10)
 rec={'name':name,'flat_rank':F.rank(),'symmetric_projection_rank':B[:10,:].rank(),'top_1_3_rank':s.Matrix(4,64,list(w)).rank()}
 reports.append(rec);print(rec,flush=True)
Path('work/255_scalar_quarter_sszero.json').write_text(json.dumps(reports,indent=2)+'\n')
