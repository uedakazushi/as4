import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from itertools import combinations
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;qs=[a*a,a*b,a*c,a*d];U=list(map(tensor_quad,qs));pairs=list(combinations(range(4),2))+[(j,4+k) for j in range(4) for k in range(6)]+[(4+i,4+j) for i,j in combinations(range(6),2)];ZZ=U+K
basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i]) for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I) for j in range(len(pairs))]);ns=M.nullspace();N=s.Matrix.hstack(*ns)
print('kernel',len(ns),'SSrank',N[:6,:].rank(),flush=True)
ps=s.symbols('t:'+str(len(ns)));co=(N*s.Matrix(ps)).applyfunc(s.expand);B=s.zeros(10)
for t,(i,j) in zip(co,pairs):B[i,j]=t;B[j,i]=-t
print('SS',B[:4,:4],flush=True);print('SSq0row',B[0,:],flush=True);print('B',B,flush=True)
Z=s.Matrix.hstack(*ZZ);F=(Z*B*Z.T).applyfunc(s.expand);print('sample_rank',B.subs(dict(zip(ps,range(1,len(ps)+1)))).rank(),flush=True)
# scalar square relation a^2: inspect if coefficient row/column q0 is necessarily zero.
Path('work/259_quarter_factor.json').write_text(json.dumps({'kernel':[list(map(str,v)) for v in ns],'parameters':list(map(str,ps)),'B':[[str(t) for t in row] for row in B.tolist()]},indent=2)+'\n')
