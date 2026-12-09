from pathlib import Path
import json,time,math,functools
import sympy as sp
from flint import fmpq_poly,fmpq
st=time.monotonic();n,m,Z,q=sp.symbols('n m Z q');data=json.load(open('work/4238_xy_one_closed_open_n_inventory.json'));inventory={};records=[]
def monic(expr):
 P=sp.Poly(expr,q,domain=sp.QQ);return P.monic()
def remember(expr,why):
 P=monic(expr);coeff=[fmpq(str(P.nth(j)))for j in range(P.degree()+1)];u,facs=fmpq_poly(coeff).factor();keys=[]
 for f,e in facs:
  f/=f.leading_coefficient();key=tuple(map(str,f.coeffs()));r=inventory.setdefault(key,{'coefficients':list(key),'degree':f.degree(),'reasons':[]})
  if why not in r['reasons']:r['reasons'].append(why)
  keys.append(list(key))
 return keys
for branch in data['records']:
 for i,rec in enumerate(branch['factors']):
  pn=sp.Poly(sp.sympify(rec['polynomial'].replace('^','**')),n,domain=sp.QQ);g=functools.reduce(math.gcd,[6]+[int(e[0])for e,c in pn.terms()if e[0]]);pm=sum(c*m**(e[0]//g)for e,c in pn.terms());R=sp.Poly(sp.resultant(pm,m**(6//g)-Z,m),Z,domain=sp.QQ);assert not R.is_zero
  if branch['branch']=='rational':mapped=sp.cancel(q**R.degree()*R.as_expr().subs(Z,-1/q))
  else:mapped=R.as_expr().subs(Z,-q)
  mapped=monic(mapped);keys=remember(mapped.as_expr(),branch['branch']+'_n_factor_'+str(i));assert len(keys)<=1
  records.append({'branch':branch['branch'],'n_factor':rec['polynomial'],'n_power_gcd':g,'q_factor_coefficients':keys})
  print('DESCENDED_N_FACTOR_TO_Q',branch['branch'],i,rec['degree'],[len(k)-1 for k in keys],time.monotonic()-st,flush=True)
remember(q,'nonzero_x');remember(q*q-1,'generic_fixed_net_normalizer');remember(q+sp.Rational(1,4),'all_constructed_conic_fibers_finite_flat');remember(q*q+34*q+1,'eight_reduced_constructed_points')
factors=list(inventory.values());degree=sum(v['degree']for v in factors);polys=[fmpq_poly([fmpq(c)for c in r['coefficients']])for r in factors];Omega=fmpq_poly([1])
for f in polys:Omega*=f
assert Omega.degree()==degree
point=next(i for i in range(2,100)if Omega(i));out={'status':'EXACT_INVARIANT_Q_FINITE_CLOSED_CONSTRUCTED_AS_OPEN_INVENTORY','q':'x^3','factor_count':len(factors),'squarefree_degree':degree,'factors':factors,'n_to_q_factor_maps':records,'nonzero_test_point':point,'nonzero_test_value':str(Omega(point)),'n_inventory_status':data['status'],'seconds':time.monotonic()-st};Path('work/4240_xy_one_closed_open_q_inventory.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_Q_CLOSED_CONSTRUCTED_AS_OPEN',len(factors),degree,'nonzero_at',point,time.monotonic()-st,flush=True)
