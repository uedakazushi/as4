import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
rec=json.load(open('work/314_ann3_with_minors.json'));t,v,x,w,y=s.symbols('t v x w y');pars=[t,v,x,w,y];dom=s.QQ_I.poly_ring(*pars);N=s.Matrix(rec['N']);free=[j for j in range(55)if j not in rec['constraint_cols']];print('FREE',free,'MATRIX',N[:,free],flush=True);A=DomainMatrix.from_Matrix(N[:,free]).convert_to(dom);Ai,den=A.inv_den();P=Ai.matmul(DomainMatrix.from_Matrix(N).convert_to(dom)).to_Matrix();dd=dom.to_sympy(den);Nr=(P/dd).applyfunc(s.cancel);assert Nr[:,free]==s.eye(4);ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));polys=[];rowdens=[]
for j in range(4):
 d=s.factor(s.lcm([s.denom(q)for q in Nr.row(j)]));jj,kk=ij[free[j]];fac=D[jj,jj]*D[kk,kk];polys.append((d*Nr.row(j)/fac).applyfunc(s.cancel));rowdens.append(d)
N=s.Matrix.vstack(*polys);print('ROW_DENOMINATORS',rowdens,flush=True);kd=s.factor(dom.to_sympy(DomainMatrix.from_Matrix(N[:,free]).convert_to(dom).det()));print('KERNEL_MINOR',kd,flush=True);u=s.symbols('u:4');B=s.zeros(11)
for co,(j,k)in zip(N.T*s.Matrix(u),ij):B[j,k]=co;B[k,j]=-co
C=(D*B*D).applyfunc(s.expand);assert all(not q.has(s.I)for q in C);rec.update(N=[[str(q)for q in row]for row in N.tolist()],kernel_pivot=free,kernel_determinant=str(kd),row_denominators=list(map(str,rowdens)),C=[[str(q)for q in row]for row in C.tolist()]);Path('work/314_ann3_normalized.json').write_text(json.dumps(rec,indent=2)+'\n');print('SAVED',flush=True)
