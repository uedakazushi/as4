import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);tau=s.Symbol('tau',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in r['kernel']]);old=json.load(open('work/2026_diagonal_zero_compact_kernel.json'));Nold=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in old['kernel']]);v=s.Matrix(s.symbols('v:12'));oldsub={v[j]:0 for j in [3,4,7,8,9]};oldsub[v[2]]=2*v[5];new=(Nold[r['free_rows'],:]*v).subs(u,1).subs(oldsub,simultaneous=True).applyfunc(s.expand);print('D0_TAU2_QQ_LINEAR_PROPOSAL_IN_UNIFIED_COORDS',list(new),flush=True)
# Inspect all original Pfaffians after the proposed six vanishing coordinates.
NR=N.copy();NR[:,5]=N[:,5]+(u+1)*N[:,2]
for j in [2,3,4,7,8,9]:NR[:,j]=s.zeros(66,1)
data=native_pfaffians(NR,(u,),(u,));polys={}
for ix,pp in data['sources']:
 if pp:
  fac=s.factor(s.sympify(str(pp),locals={'u':u}));polys[str(fac)]=1
PS=s.factor(s.sympify(str(data['SS']),locals={'u':u}));print('RESTRICTED_PS',PS,'distinctPf',len(polys),flush=True)
for p in list(polys)[:25]:print('PF',p,flush=True)
Path('work/2029_diagonal_zero_unified_restricted.json').write_text(json.dumps({'scope':'Conditionalon6unprovedzeros;noAS/necessityclaim','proposed_indices':[3,4,7,8,9],'additional_proposed_linear':'v2=(u+1)*v5','SS':str(PS),'pfaffians':list(polys)},indent=2)+'\n')
