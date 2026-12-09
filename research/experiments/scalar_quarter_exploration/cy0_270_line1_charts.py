import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
A,B,C,D=Y;u,v,w,x=s.symbols('u v w x');h=s.symbols('h:6');Pfull=[A*C,B*D,A*D+B*C];Palign=[A*C,A*D,B*C]
cases={'square_full':(A*A,Pfull),'square_align':(A*A,Palign),'square_other':(A*A,[A*C,B*C,B*D]),'product_full':(A*B,Pfull),'product_align':(A*B,Palign),'product_other':(A*B,[A*C,B*C,(A-B)*D])}
reports=[]
for name,(k,ps)in cases.items():
 qq=[q for q in [A*A,A*B,B*B]if q!=k];lift=s.Matrix([s.Poly(s.expand(p.subs({C:C+u*A+v*B,D:D+w*A+x*B},simultaneous=True)-p),*Y).coeff_monomial(q)for p in ps for q in qq]);H=lift.jacobian([u,v,w,x]);cols=H.rref()[1];rows=H[:,cols].T.rref()[1];free=[i for i in range(6)if i not in rows];vs=s.symbols('e:'+str(len(free)));g=[s.S.Zero]*6
 for i,e in zip(free,vs):g[i]=e
 qs=[k]+[s.expand(p+sum(g[2*j+l]*qq[l]for l in range(2)))for j,p in enumerate(ps)]
 print(name,'shearrank',len(cols),'quadrics',qs,flush=True)
 ZZ=list(map(tensor_quad,qs))+K;pairs=list(itertools.combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);ns=M.nullspace();print('generic kernel',len(ns),flush=True)
 reports.append({'case':name,'quadrics':list(map(str,qs)),'shear_matrix':[[str(v)for v in row]for row in H.tolist()],'shear_rank':len(cols),'pivot_rows':rows,'pivot_columns':cols,'generic_kernel':[list(map(str,n))for n in ns]})
 Path('work/270_line1_charts.json').write_text(json.dumps(reports,indent=2)+'\n')
