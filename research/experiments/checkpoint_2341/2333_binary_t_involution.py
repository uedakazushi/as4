import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS
rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);indices={pair:j for j,pair in enumerate(PAIRS)};H=s.zeros(12)
for col,row,sign in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:H[row,col]=sign
rowmap=[next((j,H[i,j])for j in range(12)if H[i,j])for i in range(12)];rows=[]
for i,j in PAIRS:
 ii,sg1=rowmap[i];jj,sg2=rowmap[j];sign=sg1*sg2
 if ii>jj:ii,jj=jj,ii;sign=-sign
 rows.append(sign*N[indices[(ii,jj)],:])
JN=s.Matrix.vstack(*rows);F=rec['free'];assert all(not co.free_symbols for co in N[F,:]);M=(N[F,:].inv()*JN[F,:]).applyfunc(s.expand);assert(N*M-JN).applyfunc(s.expand)==s.zeros(66,12);assert(M*M-s.eye(12)).applyfunc(s.expand)==s.zeros(12)
ix=[1,2,8,9];assert M[ix,[i for i in range(12)if i not in ix]]==s.zeros(4,8);block=M[ix,ix];print('EXACT_J_BLOCK',block,flush=True);K=s.QQ.frac_field(t);D=DM.from_Matrix(block).convert_to(K);eigen={}
for sg in [1,-1]:
 E=(D.transpose()-DM.eye(4,K).scalarmul(K(sg))).nullspace();eigen[str(sg)]=[[str(K.to_sympy(co))for co in row]for row in E.to_list()];print('LEFT_EIGEN',sg,eigen[str(sg)],flush=True)
Path('work/2333_binary_t_involution.json').write_text(json.dumps({'scope':'EXACT polynomialparameteroriginalframeinvolution; doesnotassertcandidateASclassification','full_matrix':[[str(co)for co in row]for row in M.tolist()],'invariant_block':[[str(co)for co in row]for row in block.tolist()],'left_eigenvectors':eigen},indent=2)+'\n')
