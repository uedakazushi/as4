import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
A,B,C,D=Y
cases={'rank2_scalar':[A*A,A*B,B*C,B*D],'rank2_distinct':[A*A,A*B,B*C,(A+B)*D],'rank2_jordan':[A*A,A*B,B*C,A*C+B*D], 'rank1_align0':[A*A,A*B,B*C+A*D,A*C],'rank1_align1':[A*A,A*B,B*C+A*D,A*C+B*B],'rank1_cross0':[A*A,A*B,B*C,A*D],'rank1_cross1':[A*A,A*B,B*C,A*D+B*B],'rank0':[A*A,A*B,A*C+B*B,A*D]}
reports=[]
for name,qs in cases.items():
 ZZ=list(map(tensor_quad,qs))+K;pairs=list(itertools.combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns);tt=s.symbols('t:'+str(len(ns)));co=N*s.Matrix(tt);BB=s.zeros(10)
 for v,(i,j) in zip(co,pairs):BB[i,j]=v;BB[j,i]=-v
 print(name,'kernel',len(ns),'SSrank',s.Matrix(list(BB[:4,:4])).jacobian(tt).rank(),flush=True)
 pp=[s.factor(pf(BB.extract(I,I)))for I in itertools.combinations(range(10),8)];gb=s.groebner([p for p in pp if p],*tt,extension=s.I);print('Pf8',list(gb),flush=True)
 reports.append({'case':name,'quadrics':list(map(str,qs)),'kernel_dimension':len(ns),'kernel':[list(map(str,n))for n in ns],'B':[[str(v)for v in row]for row in BB.tolist()],'Pf8':list(map(str,gb))})
 Path('work/268_tangent_kernels.json').write_text(json.dumps(reports,indent=2)+'\n')
