import sys,json,time,gc
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];indices=(2,3,4,5,7,8,9,10,13);odd=[v[j]for j in indices];R,*rv=ring(odd,s.GF(1009));loc={str(x):x for x in v};rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());low={v[0]:1,v[1]:2,v[6]:3}
def convert(expr):
 p=s.Poly(s.expand(expr),*odd,domain=s.QQ);out={}
 for mon,co in p.terms():out[mon]=R.domain(int(co.p)*pow(int(co.q)%1009,-1,1009)%1009)
 return R.from_dict(out)
vals={j:R(a)for j,a in((0,1),(1,2),(6,3))};vals.update(zip(indices,rv))
for name,p in rec['high_solutions'].items():vals[int(name[1:])]=convert(s.cancel(s.sympify(p,locals=loc).subs(low)))
J=[convert(s.sympify(p,locals=loc).subs(low))for p in rec['constraints']];P=convert(s.cancel(s.sympify(rec['SS_Pfaffian'],locals=loc)).as_numer_denom()[0].subs(low));Q=[]
for name in('odd_quadratics','even_quadratics'):
 report=json.loads(Path('certificates/finite_three_simple_lambda3_saturation/'+name+'.json').read_text())
 for p in report['quadratic_polynomials']:
  old=D['ring'].from_expr(s.sympify(p,locals=loc));answer=R.zero
  for mon,co in old.terms():
   cc=s.QQ.to_sympy(co);pp=R(int(cc.p)*pow(int(cc.q)%1009,-1,1009)%1009)
   for j,e in enumerate(mon):
    if e:pp*=vals[j]**e
   answer+=pp
  Q.append(answer)
q=(rv[indices.index(4)]-2*rv[indices.index(5)])*(rv[indices.index(8)]-2*rv[indices.index(10)])
def membership(sources,targets):
 mons=sorted({m for p in sources+targets for m in p.monoms()});ix={m:j for j,m in enumerate(mons)}
 def row(p):
  rr=[0]*len(mons)
  for m,c in p.terms():rr[ix[m]]=int(c)%1009
  return rr
 M=nmod_mat([row(p)for p in sources],1009);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=[row(p)for p in targets];res=nmod_mat(td,1009)-nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in td],1009)*E;return[not any(res[j,k]for k in range(res.ncols()))for j in range(len(targets))],len(sources),len(mons),rank
zz=rv[indices.index(7)];replacement=-rv[indices.index(2)]
J=[p.compose(zz,replacement)for p in J];Q=[p.compose(zz,replacement)for p in Q];q=q.compose(zz,replacement)
base=membership(J,[q]);evenQ=[p for p in Q if sum(p.monoms()[0])%2==0];extended=membership(J+evenQ,[q]);print('COLUMNZERO_NUMERIC_Q_SPAN',base,extended,flush=True)
Path('work/1264_lambda3_columnzero_numeric_span_report.json').write_text(json.dumps({'J':base,'J_plus_evenQ':extended,'scope':'GF1009low123,D=0only'},indent=2)+'\n')
