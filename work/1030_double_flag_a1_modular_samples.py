import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
p=1009;ir=next(j for j in range(p)if j*j%p==p-1);K=s.GF(p);D=build_model(False,'double3_flag_a_eps1');sv=D['symbols'];hs=s.Symbol('h');local={str(x):x for x in(*sv,hs)};reports=[]
def roots(poly,var):
 terms=s.Poly(poly,var,modulus=p).terms();return[x for x in range(p)if sum(int(co)*pow(x,mon[0],p)for mon,co in terms)%p==0]
def solutions(G,variables,assigned=None):
 assigned={}if assigned is None else assigned
 if not variables:
  if all(int(q.subs(assigned))%p==0 for q in G):yield assigned
  return
 var=variables[-1];others=set(variables[:-1]);uni=[]
 for q in G:
  expr=q.subs(assigned)
  if not(expr.free_symbols & others):
   pp=s.Poly(expr,var,modulus=p)
   if not pp.is_zero:uni.append(pp.as_expr())
 if not uni:return
 choices=roots(min(uni,key=lambda q:s.degree(q,var)),var)
 for value in choices:
  if all(int(s.Poly(q,var,modulus=p).eval(value))%p==0 for q in uni):yield from solutions(G,variables[:-1],assigned|{var:value})
for name in('v7zero_nzero','v7zero_none','Fzero_v7one','Fzero_v7v11zero'):
 pp=Path('work/1027_double_flag_a1_torus')/('double3_flag_a_eps1_'+name+'_basis.txt');polys=[s.sympify(q.replace('^','**'),locals=local)for q in pp.read_text().strip().split(',')];gauge={0:0,8:0,9:0,6:0,3:0,12:0,13:1 if name=='v7zero_none'else 0,7:1 if name=='Fzero_v7one'else 0}
 if name=='Fzero_v7v11zero':gauge[11]=0
 found=False
 if name.startswith('Fzero'):
  f=256*hs**6+9088*hs**5+48032*hs**4+63392*hs**3+4792*hs**2+3368*hs-1;hh=roots(f,hs)
 else:hh=range(1,8)
 for hv in hh:
  variables=[sv[j]for j in(2,4,5,10,11)if j not in gauge];ps=[s.expand(q.subs({hs:hv,**{sv[j]:co for j,co in gauge.items()}}))for q in polys];GG=s.groebner(ps,*variables,modulus=p,order='lex');print('GB',name,hv,len(GG.polys),flush=True)
  for sol in solutions([q.as_expr()for q in GG.polys],variables):
   vv={j:gauge.get(j,sol.get(sv[j],0))for j in range(15)};vv[1]=(1-vv[2]*pow(2,-1,p)-vv[4]-vv[5])%p
   for bvalue in(0,1):
    vv[14]=bvalue;C=D['matrix'].subs({var:vv[j]for j,var in enumerate(sv)}).applyfunc(s.expand);R=(D['frame']*C[:,:6]).applyfunc(s.expand).xreplace({s.I:s.Integer(ir)}).applyfunc(s.expand)
    def conv(co):co=s.Rational(co);return K(int(co.p))*K(int(co.q))**-1
    relations=[[(a,b,conv(R[4*a+b,j]))for a in range(4)for b in range(4)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,6);print('SAMPLE',name,hv,bvalue,vv,'H',dims,flush=True);reports.append({'case':name,'prime':p,'i':ir,'h':hv,'values':vv,'dimensions':dims})
   found=True;break
  if found:break
 if not found:print('NO_FQ_POINT',name,flush=True)
Path('work/1030_double_flag_a1_modular_samples_report.json').write_text(json.dumps(reports,indent=2)+'\n')
