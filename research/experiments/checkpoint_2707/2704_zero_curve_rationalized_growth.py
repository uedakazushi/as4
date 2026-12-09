"""Descend the original curve presentation by generator scalings, then rationalize its conic."""
from pathlib import Path
ns={};exec(Path('work/2695_zero_v11_quadratic_candidate_growth.py').read_text().split('primal=')[0],ns);globals().update(ns)
from flint import fmpq
u=s.Symbol('u',real=True);TT=s.Symbol('T',real=True);Q=s.QQ_I.frac_field(r);QTu=s.QQ_I.frac_field(TT);Qu=s.QQ_I.frac_field(u);newbase=GaussianMultivariateFunctionField(u);powers=[0,1,1,2];columns=[1,2,3,3,4,2];newR=[]
def descend(co):
 value=B.to_fraction_field(Q,co)
 def poly(pp):
  terms=pp.terms();assert all(int(mon[0])%3==0 for mon,c in terms),('NonInvariantPower',pp.as_expr())
  return sum((s.QQ_I.to_sympy(c)*TT**(int(mon[0])//3)for mon,c in terms),s.Integer(0))
 return QTu.from_sympy(poly(value.numer)/poly(value.denom))
Tvalue=16/(1+u*u);hvalue=16*u/(1+u*u)
for row in range(16):
 i,j=divmod(row,4);newrow=[]
 for k in range(6):
  coefficient=R.data[row][k]*val(r**(columns[k]-powers[i]-powers[j]));a=descend(coefficient.a);b=descend(coefficient.b);expr=s.cancel((QTu.to_sympy(a)+s.Symbol('hh')*QTu.to_sympy(b)).subs({TT:Tvalue,s.Symbol('hh'):hvalue}));newrow.append(newbase.from_sympy(expr))
 newR.append(newrow)
print('EXACT_DESCENT_AND_CONIC_RATIONALIZATION_PASS',time.monotonic()-start,flush=True)
expressions=[[str(s.factor(Qu.to_sympy(newbase.to_fraction_field(Qu,c))))for c in row]for row in newR];Path('work/2704_zero_curve_rationalized_relations.json').write_text(json.dumps({'status':'ORIGINAL_RELATIONS_EXACT_GENERATOR_DESCENT_AND_RATIONALIZATION','parameter':'u=h/r³; r³=16/(1+u²)','candidate_open':'(u²-1)*(u²+1)!=0','generator_powers':powers,'column_powers':columns,'relations':expressions,'scope':'All original curve algebras are isomorphic to the corresponding rationalized presentation when the declared units hold.'},indent=2)+'\n')
primal=[[(i,j,newR[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if newR[4*i+j][k]]for k in range(6)]
H,steps=hilbert(primal,newbase,6);print('ACTUAL_RATIONALIZED_GENERIC_H',H,time.monotonic()-start,flush=True);Path('work/2704_zero_curve_rationalized_growth.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_RATIONALIZED_GENERIC_GROWTH','H':H,'steps':steps,'seconds':time.monotonic()-start},separators=(',',':'))+'\n')
