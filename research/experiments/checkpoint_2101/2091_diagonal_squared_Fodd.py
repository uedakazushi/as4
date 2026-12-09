import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
r=json.load(open('work/1998_unified_binomial_kernel_chi1.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in r['kernel']]);h=[1,1,-1,-1,-1,1,1,-1,-1,-1,-1,1];chars=[h[PAIRS[j][0]]*h[PAIRS[j][1]] for j in r['free_rows']]
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert h[i]*h[j]==chars[col]
odd=[j for j,c in enumerate(chars) if c==-1];even=[j for j,c in enumerate(chars) if c==1];print('SQUARED_FULL_KERNEL_FCHAR',chars,'odd',odd,'even',even,flush=True)
NN=N.copy()
for j in even:NN[:,j]=s.zeros(66,1)
data=native_pfaffians(NN,(u,),(u,));P=s.factor(s.sympify(str(data['SS']),locals={'u':u}));print('SQUARED_ODD_PFAFFIAN',P,flush=True);report={'scope':'F0-oddsubspaceonly;noASclaimyet','odd_coordinates':odd,'even_coordinates':even,'SS':str(P),'den':data['unit_denominator_exponents']};Path('work/2091_diagonal_squared_Fodd.json').write_text(json.dumps(report,indent=2)+'\n')
