import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from functools import lru_cache
from sympy.polys.rings import ring
chi=int(sys.argv[1]);a,b,c,d=Y;t=s.Symbol('t',real=True);Q=[a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+t*d*d+chi*a*a]
D=reconstruct_unit_kernel(Q,(t,),(t,));print('FULL_UNIFORM_KERNEL',chi,D['kernel'].cols,'free',D['free_rows'],flush=True);v=s.symbols('v:'+str(D['kernel'].cols));C=s.zeros(12)
for co,(j,k) in zip(D['kernel']*s.Matrix(v),PAIRS):C[j,k]=s.expand(co);C[k,j]=-s.expand(co)
rr,*gens=ring((t,)+v,s.QQ);CC=[[rr.from_expr(s.expand(t*t*co)) for co in C.row(j)] for j in range(12)]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),rr.zero)
P=s.factor(pf(tuple(range(6))).as_expr());print('SCALED_PS',P,flush=True)
Path(f'work/1941_rankone_traceful_uniform_kernel_chi{chi}.json').write_text(json.dumps({'chi':chi,'parameter':'t!=0','kernel_dimension':D['kernel'].cols,'free_rows':D['free_rows'],'kernel':[[str(co) for co in row] for row in D['kernel'].tolist()],'scaled_SS_Pf':str(P)},indent=2)+'\n')
