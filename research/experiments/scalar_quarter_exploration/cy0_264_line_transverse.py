import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y
cases={'segre':[a*c,a*d,b*c,b*d],'cubic_triple':[a*c,a*d,b*c-a*a,b*d],'cubic_double':[a*c,a*d,b*c-a*b,b*d],'cubic_distinct':[a*c,a*d,b*c-a*b+b*b,b*d],'quadratic_double':[a*c,a*d,b*c-a*a,b*d-a*b],'quadratic_distinct':[a*c,a*d,b*c-a*b,b*d-b*b]}
reports=[]
for name,qs in cases.items():
 Z=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)];basis=s.Matrix.hstack(*[s.kronecker_product(Z[i],Z[j])-s.kronecker_product(Z[j],Z[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns)
 print(name,'kernel',len(ns),'SSdim',N[:6,:].rank(),flush=True)
 ps=s.symbols('t:'+str(len(ns)));co=(N*s.Matrix(ps)).applyfunc(s.expand);B=s.zeros(10)
 for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
 C=B.subs(dict(zip(ps,range(1,len(ps)+1))));print('sample',C.rank(),'U',C[:4,:].rank(),flush=True)
 reports.append({'case':name,'quadrics':list(map(str,qs)),'kernel':[list(map(str,v)) for v in ns],'matrix':[[str(v) for v in row] for row in B.tolist()]})
Path('work/264_line_transverse.json').write_text(json.dumps(reports,indent=2)+'\n')
