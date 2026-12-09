from pathlib import Path
import json,time,sys,sympy as s
from flint import nmod_mat,fmpq,fmpq_mat,fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];print('COLUMN0_NONZERO',[(i,j,str(nn['C'][i][j].derivative(0)))for i in range(12)for j in range(i+1,12)if nn['C'][i][j].derivative(0)])
print('P_DEGREES',nn['SS'].degrees())
print('BORDER_VARIABLE_DEGREES',[p.degrees()[:12]for ix,p in nn['sources']if ix[:6]==tuple(range(6))])
