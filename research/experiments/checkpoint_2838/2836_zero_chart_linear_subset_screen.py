from pathlib import Path
import json,time,sys
import sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];ch=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(t):t for t in params}).subs({x:1,y:1,u:1,w:0})for c in row[:11]]for row in ch['polynomial_kernel']]);nn=native_pfaffians(N,(s.Symbol('unused'),),());g=nn['context'].gens();P=nn['SS'];L=[g[0]+g[8]-g[10],g[1]-g[8]-2*g[9]+2*g[10],g[2]-g[8]-g[9]+g[10],g[3]+g[8]+g[9]-g[10],2*g[4]-g[8],g[5]-g[10],g[6]-g[8]-g[9],g[7]-g[8]-2*g[9]];prime=1009;results=[]
for minimum in [6,5]:
 polys=[p*g[k]for ix,p in nn['sources']if sum(i<6 for i in ix)>=minimum for k in range(11)];targets=[P*g[10]*l for l in L];mons=sorted(set(m for p in polys+targets for m in p.to_dict()));columns={m:j for j,m in enumerate(mons)}
 def row(p):
  r=[0]*len(mons)
  for m,c in p.to_dict().items():r[columns[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  return r
 rows=[row(p)for p in polys];rank=nmod_mat(rows,prime).rank();rr=[]
 for j,t in enumerate(targets):
  rk=nmod_mat(rows+[row(t)],prime).rank();rr.append(rk==rank)
 print('FIXED_ZERO_CHART_P_U10_L_SUBSET',minimum,len(polys),len(mons),rank,rr,time.monotonic()-start,flush=True);results.append({'minimum_S_overlap':minimum,'sources':len(polys),'columns':len(mons),'rank':rank,'targets_in_span':rr})
Path('work/2836_zero_chart_linear_subset_screen.json').write_text(json.dumps({'status':'FINITE_FIELD_BOUNDED_SUBSET_DEGREE5_SCREEN','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
