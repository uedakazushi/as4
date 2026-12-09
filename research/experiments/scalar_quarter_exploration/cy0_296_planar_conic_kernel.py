import json,sympy as s,sys,time
from pathlib import Path
from itertools import combinations
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from sympy.polys.rings import ring
from functools import lru_cache
start=time.monotonic();a,b,c,d=Y;out=[]
for name,q in [('smooth',b*c-d*d),('reducible',b*c),('double',b*b)]:
 U=[a*a,a*b,a*c,a*d,q];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);pairs=list(combinations(range(11),2));M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in pairs]);N=M.nullspace();t=s.symbols('t:'+str(len(N)));B=s.zeros(11)
 for val,(j,k)in zip(s.Matrix.hstack(*N)*s.Matrix(t),pairs):B[j,k]=val;B[k,j]=-val
 print(name,'KERNEL',len(N),'SSrank',B[:5,:5].rank(),'SymRows',B[:5,:].rank(),flush=True)
 out.append({'name':name,'U':list(map(str,U)),'kernel':[[str(v)for v in col]for col in N],'B':B.tolist(),'SS_rank':B[:5,:5].rank(),'symmetric_rows_rank':B[:5,:].rank()})
Path('work/296_planar_conic_kernels.json').write_text(json.dumps(out,indent=2,default=str)+'\n');print('DONE',time.monotonic()-start,flush=True)
