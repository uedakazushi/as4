"""Exact finite closed coefficient open from 394 original filtration inverse norms."""
from pathlib import Path
import json,hashlib,time,sys,math,functools
import sympy as sp
from flint import fmpq_poly,fmpq
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from xy_one_closed_Koszul_inventory import derive_n_inventory
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_effective_closed_constructed_AS_open'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
assert json.loads((ROOT/inp['parent_certificate']).read_text())['status']=='PASS_GENERIC_XY_ONE_EIGHT_CONSTRUCTED_KOSZUL_AS_POINTS'
actual=derive_n_inventory(ROOT/inp['parent_verifier']);expected=json.loads((ROOT/inp['n_factor_data']).read_text())
assert [r['factor_count']for r in actual['records']]==[16,19]
assert [r['total_squarefree_degree']for r in actual['records']]==[172,223]
for a,b in zip(actual['records'],expected['records']):
 assert a['branch']==b['branch'] and a['inverse_norms_checked']==b['inverse_norms_checked']==197
 assert sorted(v['polynomial']for v in a['factors'])==sorted(v['polynomial']for v in b['factors'])
def descend():
 st=time.monotonic()
 n,m,Z,q=sp.symbols('n m Z q');data=actual;inventory={};records=[]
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
 point=next(i for i in range(2,100)if Omega(i));
 return {'factors':factors,'maps':records,'degree':degree,'point':point,'value':str(Omega(point))}

r=descend();expectedq=json.loads((ROOT/inp['q_factor_data']).read_text());assert r['factors']==expectedq['factors'] and r['maps']==expectedq['n_to_q_factor_maps'];assert len(r['factors'])==27 and r['degree']==128 and r['point']==2 and r['value']==expectedq['nonzero_test_value']
Omega=fmpq_poly([1])
for item in r['factors']:Omega*=fmpq_poly([fmpq(c)for c in item['coefficients']])
for coeffs in [[0,1],[1,1],[fmpq(1,9),1],[fmpq(1,4),1],[25,1],[-1,0,1],[1,34,1]]:
 assert not Omega%fmpq_poly(coeffs),'MISSING_CLOSED_CONIC_OR_NORMALIZER_EXCLUSION'
report={'status':'PASS_EFFECTIVE_ALL_CLOSED_XY_ONE_CONSTRUCTED_AS_OPEN','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'n_factor_counts':[16,19],'n_squarefree_degrees':[172,223],'inverse_norms_checked':394,'all_source_and_point_coefficients_regular_on_declared_open':True,'q_factor_count':27,'Omega_degree':128,'Omega_nonzero_at':2,'Omega_value_at_2':r['value'],'all_resultant_maps_verified':35,'all_closed_conic_flatness_and_reducedness_exclusions_verified':True,'constructed_Punit_points':8,'constructed_classes_per_Nak_sign':4,'graded_automorphism_group':'Gm','auxiliary_quadratic_discriminant_not_inverted':True,'ambient_exhaustion_proved':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
