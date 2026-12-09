import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from itertools import combinations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y
cases={'outside0':[a*b,a*c,a*d,b*b+c*d],'outside1':[a*b,a*c,a*d,a*a+b*b+c*d], 'inside_rank2':[a*a,a*b,a*c,b*c+d*d],'inside_rank1':[a*a,a*b,a*c,b*b+c*d]}
report=[]
for name,qs in cases.items():
 Z=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)];basis=s.Matrix.hstack(*[s.kronecker_product(Z[i],Z[j])-s.kronecker_product(Z[j],Z[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns)
 print(name,'kernel',len(ns),'SSrank',N[:6,:].rank(),flush=True)
 ps=s.symbols('t:'+str(len(ns)));co=(N*s.Matrix(ps)).applyfunc(s.expand);B=s.zeros(10)
 for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
 print('q3row',B[3,:],flush=True)
 print('SS',B[:4,:4],flush=True)
 report.append({'case':name,'quadrics':list(map(str,qs)),'kernel':[list(map(str,v)) for v in ns],'B':[[str(v) for v in row] for row in B.tolist()]})
Path('work/261_smooth_conic.json').write_text(json.dumps(report,indent=2)+'\n')
