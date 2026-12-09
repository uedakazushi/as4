import sys,json,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(False,'simple3_lambda3');v=D['symbols'];l=-2+s.sqrt(3);j=s.I/2;h=j*(l-1)/4;freevals={v[8]:j*(3*l+7)/2,v[9]:j*(l+2),v[10]:h,v[13]:j,v[11]:s.Integer(-2),v[12]:s.Integer(-2),v[14]:-(l+2)/8};atlas=json.loads(Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').read_text())['cases'][0];r,ell=s.symbols('r ell');loc=dict(zip(map(str,v),v));loc.update({'r':r,'ell':ell});su={v[0]:s.Integer(0),v[1]:s.Integer(1),v[6]:s.Integer(1),**freevals}
for key,text in atlas['solutions'].items():su[loc[key]]=s.cancel(s.sympify(text,locals=loc).subs({r:1,ell:l},simultaneous=True).subs(freevals,simultaneous=True))
K=s.QQ.algebraic_field(s.I,s.sqrt(3));values={q:K.from_sympy(co)for q,co in su.items()};allvars=list(v)+[ell];values[ell]=K.from_sympy(l);R,*_=ring(allvars,s.QQ_I)
def evaluate(p):
 out=K.zero
 for mon,co in p.terms():
  term=K.from_sympy(R.domain.to_sympy(co))
  for var,e in zip(allvars,mon):
   if e:term*=values[var]**e
  out+=term
 return out
rec=json.loads(Path('work/1473_lambda3_onezero_F0_finite_generic_data.json').read_text())
for text in rec['constraints']:
 num,den=s.cancel(s.sympify(text,locals=loc)).as_numer_denom();assert evaluate(R.from_expr(den));assert not evaluate(R.from_expr(num))
P=evaluate(R.from_expr(D['pfaffian'].as_expr()));assert not(P*K.from_sympy(16*j*(l+2)/3)-K.one);RR=D['frame']*D['matrix'][:,:6];rows=[[evaluate(R.from_expr(s.expand(RR[word,col])))for word in range(16)]for col in range(6)];E,piv=DM(rows,(6,16),K).rref();assert len(piv)==6;rel=[[(word//4,word%4,c)for word,c in enumerate(row)if c]for row in E.to_list()];dims,stages=hilbert(rel,K,5);print('F0_ZERO_EXCEPTION_H_A',dims,flush=True);Path('work/1513_lambda3_F0_zero_exception_growth_report.json').write_text(json.dumps({'scope':'AllfourQQexceptionpointsbydnegandQsqrt3conjugation;allQandphysicalPinversechecked','ell':'-2+sqrt(3)','j':'i/2','values':{str(q):str(s.simplify(p))for q,p in su.items()},'H_A':dims,'stages':stages},indent=2)+'\n')
