import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import combinations
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_parametric_schur_cas import prepare_schur
r=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in r['kernel']]);v=s.symbols('v:12');vals=list(v);vals[1]=1;vals[5]=vals[8]=0;C=s.zeros(12)
for co,(j,k) in zip(N*s.Matrix(vals),PAIRS):C[j,k]=s.expand(co);C[k,j]=-s.expand(co)
known=[]
for i,j,k,l in combinations(range(12),4):
 p=s.expand(C[i,j]*C[k,l]-C[i,k]*C[j,l]+C[i,l]*C[j,k])
 if p!=0 and not(p.free_symbols-{t}):known.append({'indices':[i,j,k,l],'Pf4':str(s.factor(p))})
print('KNOWN_PF4',known,flush=True)
pre=prepare_schur({'parameters':(t,),'inverted_parameters':(t,),'kernel':N});P=pre['SS']
for j,val in [(1,1),(5,0),(8,0)]:P=P.compose(pre['polynomial_ring'].gens[j],pre['polynomial_ring'](val))
print('SS_FACTOR',s.factor(P.as_expr()),flush=True);Path('work/1975_traceful_flag1_small_pivots.json').write_text(json.dumps(known,indent=2)+'\n')
