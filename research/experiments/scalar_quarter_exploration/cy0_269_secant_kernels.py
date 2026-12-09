import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
A,B,C,D=Y;z=s.symbols('z')
cases={'zero':[A*A,B*B,A*C,A*D],'scalar':[A*A,B*B,(A+B)*C,(A+B)*D],'diagonal':[A*A,B*B,(A+B)*C,(A+z*B)*D],'jordan0':[A*A,B*B,A*C,A*D+B*C],'jordan1':[A*A,B*B,(A+B)*C,(A+B)*D+B*C],'singular':[A*A,B*B,A*C,B*D]}
reports=[]
for name,qs in cases.items():
 ZZ=list(map(tensor_quad,qs))+K;pairs=list(itertools.combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns);tt=s.symbols('t:'+str(len(ns)));co=N*s.Matrix(tt);BB=s.zeros(10)
 for v,(i,j) in zip(co,pairs):BB[i,j]=v;BB[j,i]=-v
 print(name,'kernel',len(ns),'SSrank',s.Matrix(list(BB[:4,:4])).jacobian(tt).rank(),flush=True)
 rec={'case':name,'quadrics':list(map(str,qs)),'kernel_dimension':len(ns),'kernel':[list(map(str,n))for n in ns],'B':[[str(v)for v in row]for row in BB.tolist()]}
 if name=='diagonal':
  rr,piv=M.rref();rows=M[:,piv].T.rref()[1];minor=s.factor(M.extract(rows,piv).det());print('rank pivot',len(piv),minor,flush=True);rec['rank_pivot']=str(minor);rec['pivot_rows']=rows;rec['pivot_columns']=piv
  for val in [0,1,-1,s.I,-s.I]:print('special',val,'kernel',45-M.subs(z,val).rank(),flush=True)
 pp=[s.factor(pf(BB.extract(I,I)))for I in itertools.combinations(range(10),8)];gb=s.groebner([p for p in pp if p],*tt,domain=s.QQ_I.frac_field(z)if name=='diagonal'else s.QQ_I);print('Pf8',list(gb),flush=True);rec['Pf8']=list(map(str,gb));reports.append(rec)
 Path('work/269_secant_kernels.json').write_text(json.dumps(reports,indent=2)+'\n')
