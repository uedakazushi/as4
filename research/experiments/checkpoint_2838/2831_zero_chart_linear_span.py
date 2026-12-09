from pathlib import Path
import json,time,sys
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];ch=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(t):t for t in params}).subs({x:1,y:1,u:1,w:0})for c in row[:11]]for row in ch['polynomial_kernel']]);nn=native_pfaffians(N,(s.Symbol('unused'),),());g=nn['context'].gens();P=nn['SS'];L=[g[0]+g[8]-g[10],g[1]-g[8]-2*g[9]+2*g[10],g[2]-g[8]-g[9]+g[10],g[3]+g[8]+g[9]-g[10],2*g[4]-g[8],g[5]-g[10],g[6]-g[8]-g[9],g[7]-g[8]-2*g[9]];polys=[p for _,p in nn['sources']];targets=[P*l for l in L];mons=sorted(set(m for p in polys+targets for m in p.to_dict()));columns={m:j for j,m in enumerate(mons)};prime=1009
def row(p):
 r=[0]*len(mons)
 for m,c in p.to_dict().items():r[columns[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
 return r
rows=[row(p)for p in polys];M=nmod_mat(rows,prime);rank=M.rank();results=[]
for j,t in enumerate(targets):
 rk=nmod_mat(rows+[row(t)],prime).rank();results.append(rk==rank);print('ZERO_CHART_FIXED_P_LINEAR_DEGREE4_SPAN',j,rk==rank,rank,rk,len(mons),flush=True)
Path('work/2831_zero_chart_linear_span.json').write_text(json.dumps({'status':'FINITE_FIELD_BOUNDED_DEGREE4_SCREEN_ONLY','prime':prime,'source_rank':rank,'monomials':len(mons),'target_in_span':results,'seconds':time.monotonic()-start},indent=2)+'\n')
