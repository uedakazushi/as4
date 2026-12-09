from pathlib import Path
import json,time,sys,itertools,sympy as s
from flint import fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta,t,rho=s.symbols('xi eta t rho',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();parent=json.loads(Path('work/2897_exact_quadratic_parameter_Pf_lifts.json').read_text());cubics=[fmpq_mpoly(r['divided_equation'],ctx)for r in parent['nonzero_chart_equations']];prime=1009;xx,ee=3,5
def ev(poly):
 out={}
 for m,c in poly.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,m[-2],prime)*pow(ee,m[-1],prime)%prime;k=m[:12];out[k]=(out.get(k,0)+co)%prime
 return out
factor=json.loads(Path('work/2926_new_quartic_probe.json').read_text())['quartics'][0]['factors'][1][0];K=fmpq_mpoly(factor,ctx);pp=[ev(p)for p in cubics]+[ev(K)];mons=sorted(set(m for p in pp for m in p));A=nmod_mat([[p.get(m,0)for m in mons]for p in pp],prime);print('CUBIC_K_RANK',nmod_mat(A.tolist()[:-1],prime).rank(),A.rank());
