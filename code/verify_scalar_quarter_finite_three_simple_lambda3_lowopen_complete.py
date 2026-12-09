import sys,json,time,hashlib,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
start=time.monotonic();source=build_family(True);F=source['quadratic_field'];r,z,T=source['quadratic_parameters'];old=s.QQ_I.frac_field(r,z);R,S,X=[F.from_sympy(v)for v in(r,z,T)];e=R-S-1
simple=S*e**3*(R-X-S+1)*(X-1)*(X-e)/(2*(S+1)**2*(R-S)**3);assert not(simple-source['quadratic_PfSS_over_odd_scale']);assert not((X+e)*(X-e)-2*(S+1)*(R-S));print('FULL_SURFACE_PFAFFIAN_DOMAIN_FACTORIZATION_PASS',flush=True)
q=(R+X)/(S+1);assert not((q*(S+1)+(S-1)/q)/2-R);assert not((q*(S+1)-(S-1)/q)/2-X)
D=q*(S+1)-F.from_sympy(s.I)*(S-1);Db=q*(S+1)+F.from_sympy(s.I)*(S-1)
assert not((q+F.from_sympy(s.I))*D/(2*q)-(R+F.from_sympy(s.I)))
assert not((q-F.from_sympy(s.I))*D/(2*q)-(X-F.from_sympy(s.I)*S))
assert not((q-F.from_sympy(s.I))*Db/(2*q)-(R-F.from_sympy(s.I)))
assert not((q+F.from_sympy(s.I))*Db/(2*q)-(X+F.from_sympy(s.I)*S))
# Full generator-transposition action on all fifteen canonical coordinates.
Dmod=source['model'];v=Dmod['symbols'];actions=json.loads(Path('certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_isomorphism_certificate.json').read_text())['all_twelve_exact_actions'];ab=next(a for a in actions if a['permutation']==[1,0,2]and a['d_sign']==1);loc=dict(zip(map(str,v),v));coords=source['quadratic_coordinates_over_scale'];odd={2,3,4,5,7,8,9,10,13};cache={};Rnew=F.one/R;Snew=-S/R;Xnew=X/R

def coefficient(co):
 if co in cache:return cache[co]
 def polynomial(pp):
  out=F.zero
  for mon,a in pp.terms():out+=F.from_sympy(old.domain.to_sympy(a))*Rnew**mon[0]*Snew**mon[1]
  return out
 value=polynomial(co.numer)/polynomial(co.denom);cache[co]=value;return value

def image(co):
 out=F.zero
 for cc in co.rep.to_list():out=out*Xnew+coefficient(cc)
 return out
base=old.field.ring.from_expr(r*z*(z+1)*(r-z)*(r-z-1));denominator_checks=0
for value in source['quadratic_W_field']+sum(source['quadratic_relations_field'],[])+list(coords.values())+[source['quadratic_odd_scale_squared'],source['quadratic_PfSS_over_odd_scale']]:
 for cc in value.rep.to_list():
  pp=cc.denom
  while max(map(sum,pp.monoms()),default=0)>0:
   common=pp.gcd(base);assert max(map(sum,common.monoms()),default=0)>0,('Unexpectedfullsurfacecoefficientdenominator',s.sstr(pp.as_expr()));pp=pp.exquo(common)
  denominator_checks+=1
print('FULL_SURFACE_ALL_COEFFICIENT_DENOMINATORS_PHYSICAL_UNITS_PASS',denominator_checks,flush=True)
checks=0
for j,text in enumerate(ab['coordinates']):
 pp=s.Poly(s.sympify(text,locals=loc),*v,domain=s.QQ);out=F.zero
 for mon,a in pp.terms():
  assert sum(mon)==1;idx=next(k for k,power in enumerate(mon)if power);assert(idx in odd)==(j in odd);out+=F.from_sympy(a)*coords[idx]
 if j not in odd:out/=R
 assert not(out-image(coords[j])),j;checks+=1
assert not(image(source['quadratic_odd_scale_squared'])-source['quadratic_odd_scale_squared']/R**2)
assert not(image(source['quadratic_PfSS_over_odd_scale'])-source['quadratic_PfSS_over_odd_scale']/R**2)
print('FULL_SURFACE_INVOLUTION_ALL15_AND_SCALE_PFAFFIAN_PASS',checks,time.monotonic()-start,flush=True)
dependencies=[]
for name in('lowopen_uniform_regular','Tzero_regular','lowopen_boundary_regular','lowopen_cover','lowopen_isomorphism'):
 path=Path(__file__).resolve().parents[1]/'certificates'/('scalar_quarter_finite_three_simple_lambda3_'+name+'_certificate.json');record=json.loads(path.read_text());assert record['status']=='PASS',name;dependencies.append({'certificate':str(path.relative_to(Path(__file__).resolve().parents[1])),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
# The exceptional rational-chart fiber is transported to q'=-1 by the
# exact all-coordinate involution, not inferred from generic regularity.
rv=s.Symbol('rho');qprime=(1+T)/(r-z);assert not s.cancel(qprime.subs({r:rv,z:1,T:-rv},simultaneous=True)+1)
report={'status':'PASS','scope':'Everypointofthenormalizedlowproductnonzerolambda3surfaceisKoszulAS4;completecandidatecoverageandfullisoAut.',
 'surface':'T²=r²-s²+1','domain':'r*s*(s+1)*(r-s)*(r-s-1)*(T-1)*(r-T-s+1)!=0',
 'PfSS_over_odd_scale':'s*(r-s-1)^3*(r-T-s+1)*(T-1)*(T-r+s+1)/(2*(s+1)^2*(r-s)^3)',
 'all_original_surface_coefficients_physical_unit_denominators':denominator_checks,
 'all_15_coordinate_involution_checks':checks,'scale_and_Pfaffian_involution_checked':True,
 'qchart_boundary':'q0=>s1,T=-r;exactinvolutiongivesqprime=-1;PfSSdomainexcludesr=+-1there',
 'point_chart_boundary':'AllfourfactoridentitiesplaceD0=0onthetwoentirelyregularcurves',
 'isomorphism_criterion':'(rprime,sprime,Tprime)=(r,s,T)or(1/r,-s/r,T/r)',
 'graded_Aut':'Gm x C2 iff r=-1,T=0,s²=2;Gmotherwise',
 'dependencies':dependencies,'limitations':['Onezeroboundaryintegrationandglobalclassificationremainseparate.','Independent audit pending;novelty unsearched;finite-three30/31untilprojectionintegration.'],'elapsed_seconds':time.monotonic()-start}
(Path(__file__).resolve().parents[1]/'certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_complete_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholelowopensurfaceregularclassification/fullisoAut/allqchartboundaries',flush=True)
