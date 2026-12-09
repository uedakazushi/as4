import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from flint import nmod_mat
from sympy.polys.modulargcd import _integer_rational_reconstruction
from sympy.polys.matrices import DomainMatrix as DM
v=s.symbols('v:15');h,u=s.symbols('h u');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];loc={str(x):x for x in v};loc.update({'h':h,'u':u});text=Path('work/1248_lambda3_msolve/generic_aux.out').read_text();text='\n'.join(line for line in text.splitlines()if not line.startswith('#'));a=text.index('[');b=text.index(']');variables=odd+[v[1],v[6],h,u];small=[]
for line in text[a+1:b].splitlines():
 line=line.strip().rstrip(',')
 if not line:continue
 p=s.sympify(line.replace('^','**'),locals=loc)
 if s.Poly(p,*variables).total_degree()>2:break
 out=0
 for mon,co in s.Poly(p,*variables).terms():
  cc=_integer_rational_reconstruction(int(co)%1009,1009,s.ZZ)
  if cc is None:break
  out+=s.QQ.to_sympy(cc)*s.prod(x**e for x,e in zip(variables,mon))
 else:small.append(s.expand(out));print('SMALL_QUADRATIC',s.factor(out),flush=True)
rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());J=[s.expand(s.sympify(p,locals=loc).subs({v[0]:1,v[1]:2,v[6]:3}))for p in rec['constraints']];q=(v[4]-2*v[5])*(v[8]-2*v[10]);mons=sorted({m for p in J+[q]for m in s.Poly(p,*odd).monoms()});idx={m:j for j,m in enumerate(mons)}
def row(p):
 out=[0]*len(mons)
 for m,c in s.Poly(p,*odd).terms():out[idx[m]]=int(c)%1009
 return out
M=nmod_mat([row(p)for p in J],1009);E,rank=M.rref();ee=E.tolist()[:rank];piv=[next(j for j,c in enumerate(rr)if c)for rr in ee];td=row(q);res=nmod_mat([td],1009)-nmod_mat([[td[j]for j in piv]],1009)*nmod_mat(ee,1009);member=not any(res[0,j]for j in range(res.ncols()));print('Q1_IN_NUMERIC_INITIAL_QUADRATIC_SPAN',member,'RANK',rank,flush=True);Path('work/1250_lambda3_quadratic_basis_probe_report.json').write_text(json.dumps({'quadratic_candidates':list(map(str,small)),'q1_numeric_span_member':member,'initial_quadratic_rank':rank},indent=2)+'\n')
