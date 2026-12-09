import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import combinations,product
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model();r,t=s.symbols('r t');K=s.QQ_I.frac_field(r,t);rr,tt=map(K.from_sympy,(r,t));zz=K.convert(int(sys.argv[1]));ii=K.from_sympy(s.I);u=ii*(1-rr*rr)/(1+rr*rr);y=2*ii*rr/(1+rr*rr);B=y-u;m=tt*(2*u*B-1)/2;x=B-2*m;n=tt*u*u+tt*u*y+tt/2-(u+y)/2
vals={0:-K.one/2,1:-K.one/2,2:u,3:zz,4:tt,5:2*n,7:m,8:x,9:tt,12:K.one,13:n,14:K.one}
N=D['kernel'];C=[[K.zero]*12 for _ in range(12)]
for j,(a,b)in enumerate(combinations(range(12),2)):
 co=sum((K.from_sympy(N[j,k])*vals.get(k,K.zero)for k in range(15)),K.zero);C[a][b]=co;C[b][a]=-co
CD=DomainMatrix(C,(12,12),K);print('MATRIX_BUILT',flush=True)
R=(DomainMatrix.from_Matrix(D['frame']).convert_to(K)*CD.extract(list(range(12)),list(range(6)))).to_list();matrix=[]
for side in(0,1):
 for j in range(6):
  for aa in range(4):
   row=[K.zero]*64
   for bb,cc in product(range(4),repeat=2):
    co=R[4*bb+cc][j]
    if co:
     word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=co
   matrix.append(row)
M=DomainMatrix(matrix,(48,64),K);ech,piv=M.rref();rank=len(piv);A=M.extract(list(range(48)),list(piv));B=ech.extract(list(range(rank)),list(range(64)));assert(M-A*B).is_zero_matrix;print('RANK',rank,flush=True)
open('work/928_finite3_both_axes_z'+sys.argv[1]+'_report.json','w').write(json.dumps({'rank':rank,'parameters':['r','t'],'normalized_z':int(sys.argv[1]),'rational_conic_chart':'u=i(1-r^2)/(1+r^2),y=2ir/(1+r^2)','missing_point':'u=-i,y=0 not checked'},indent=2)+'\n')
