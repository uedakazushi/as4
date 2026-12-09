import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
for name in ['C_free_bc','C_free_bd']:
 r=json.loads(Path('work/352_'+name+'_full.json').read_text());N=s.Matrix(r['N']);N=(N[:,r['kernel_pivot']].inv()*N).applyfunc(s.cancel);r['rational_N']=[[str(e)for e in row]for row in N.tolist()]
 from itertools import combinations
 z=s.symbols('z:4');T=s.zeros(11)
 for e,(j,k)in zip(N.T*s.Matrix(z),combinations(range(11),2)):T[j,k]=e;T[k,j]=-e
 D=s.diag(*([1]*5+[-s.I]*6));C=(D*T*D).applyfunc(s.cancel);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in r['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*C).applyfunc(s.cancel);out=[name]
 for j in range(11):out.append('COL '+str(j)+' '+str([(k,s.factor(e))for k,e in enumerate(F[:,j])if e]))
 Path('work/352_'+name+'_columns.txt').write_text('\n'.join(out)+'\n');r.update(rational_C=[[str(e)for e in row]for row in C.tolist()]);Path('work/352_'+name+'_rational.json').write_text(json.dumps(r,indent=2)+'\n');print(name,flush=True)
