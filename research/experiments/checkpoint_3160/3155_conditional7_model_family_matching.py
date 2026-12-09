from pathlib import Path
prefix=Path('work/3153_conditional_seven_planes_candidate.py').read_text().split("meta={'status':")[0]
exec(compile(prefix,'conditional7_model_data','exec'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
from functools import lru_cache
LL,z0,z1,decode=make_DLC_Laurent_space(ctx);D=g[-2]**2-4*g[-1];L0=g[-1]-g[-2]+1;C0=9*g[-1]-2*g[-2]**2-g[-2]+1;rhoN=g[-2]+2*g[9];bad=2*g[-2]+3*g[9]-1;expected=g[-1]**2*rhoN**2*bad*(g[9]+1)**4*(g[9]+g[-2])/2
actual=PP.compose(*sub).compose(*modelzero);_,rem=divmod(actual-g[-1]**pk*expected,Q);assert not rem
for ix,p in nn['sources']:
 pp,k=rescale_eta_v0(p);_,rem=divmod(pp.compose(*sub).compose(*modelzero),Q);assert not rem
print('ALL495_MODEL_ORIGINAL_PFAFFIANS_MOD_Q_AND_P_FORMULA_PASS',time.monotonic()-start,flush=True)
y=s.symbols('y',real=True);qbase=s.Poly(t*t+xi*t+eta,t,domain=s.QQ.poly_ring(xi,eta));Fy=s.Poly(y**3-eta,y,domain=s.QQ.poly_ring(xi,eta,t));Qt=s.Poly(t*t+xi*t+eta,t,domain=s.QQ.poly_ring(xi,eta,y));Rho=xi+2*t;A=2*xi+3*t-1;B=t+1;DD=xi**2-4*eta;LLs=eta-xi+1;CC=9*eta-2*xi**2-xi+1
pmodel=s.Poly(eta**2*Rho**2*A*B**4*(t+xi)/2,t,domain=s.QQ.poly_ring(xi,eta)).rem(qbase);u,v=pmodel.nth(0),pmodel.nth(1);normP=s.expand(u*u-xi*u*v+eta*v*v);assert s.expand(normP-eta**5*DD**2*CC*LLs**4/4)==0
delta=s.Poly(-256*Rho*A*B,t,domain=s.QQ.poly_ring(xi,eta)).rem(qbase);u,v=delta.nth(0),delta.nth(1);normDelta=s.expand(u*u-xi*u*v+eta*v*v);assert s.expand(normDelta+65536*DD*CC*LLs)==0
lit=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json').read_text());T=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in lit['compact_change']]);ell=lit['original_coordinate_weights_ell'];V=T*s.Matrix(E)
famref=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers.json').read_text())['family_input'];fam=json.loads(Path(famref).read_text());fx,fr=s.symbols('x r',real=True);xv=xi/y;rv=Rho/y;checks=[]
def nativeparam(expr):return ctx.from_dict({(0,)*12+tuple(map(int,m)):fmpq(str(c))for m,c in s.Poly(expr,xi,eta,domain=s.QQ).terms()})
@lru_cache(maxsize=None)
def denominator_norm(den):
 py=s.Poly(den,y,domain=s.QQ.poly_ring(xi,eta,t)).rem(Fy);a,b,c=[py.nth(i)for i in range(3)];ny=s.expand(a**3+eta*b**3+eta**2*c**3-3*eta*a*b*c);pt=s.Poly(ny,t,domain=s.QQ.poly_ring(xi,eta)).rem(qbase);u,v=pt.nth(0),pt.nth(1);norm=s.expand(u*u-xi*u*v+eta*v*v);assert norm and LL(nativeparam(norm)).unit();return str(norm)
def regular(expr):
 num,den=s.cancel(expr).as_numer_denom();denominator_norm(den);return num,den
for j in range(12):
 actualj=s.cancel(y**(ell[j]-2)*V[j]);known=s.cancel(s.sympify(fam['u'][j],locals={'x':fx,'r':fr}).subs({fx:xv,fr:rv}));regular(actualj);regular(known);num,den=regular(actualj-known);r1=s.Poly(num,y,domain=s.QQ.poly_ring(xi,eta,t)).rem(Fy).as_expr();assert not s.Poly(r1,t,domain=s.QQ.poly_ring(xi,eta,y)).rem(Qt);checks.append(j)
 print('ORIGINAL_FAMILY_COEFFICIENT_MOD_Q_CUBIC_PASS',j,time.monotonic()-start,flush=True)
Df=fr*(fx*fx-fr*fr)*((fx+3*fr)*(fx*fx-fr*fr)-8)*((fx+fr)*(fx-fr)**2-8)
for expr in [(xv*xv-rv*rv)/4-y,Df.subs({fx:xv,fr:rv})+256*Rho*A*B]:
 num,den=regular(expr);r1=s.Poly(num,y,domain=s.QQ.poly_ring(xi,eta,t)).rem(Fy).as_expr();assert not s.Poly(r1,t,domain=s.QQ.poly_ring(xi,eta,y)).rem(Qt)
report={'status':'ALL_QQ_CONDITIONAL_MODEL_ORIGINAL_FAMILY_MATCHING_AND_NORM_UNITS_PASS','all495_original_model_Pfaffians_mod_Q':True,'native_model_P_formula_eta_scaling':pk,'norm_native_P':'eta^5*D^2*C*L^4/4','family_delta':'-256*(xi+2t)*(2xi+3t-1)*(t+1)','norm_family_delta':'-65536*D*C*L','all12_original_family_matching_mod_Q_and_y_cubic':checks,'denominator_norm_checked_separately_on_actual_and_known_and_difference':True,'distinct_denominator_norm_checks':denominator_norm.cache_info().currsize,'known_AS_dependency':'603 allclosedBAS, deltaunit','only_conditional_model_planes_coverage':True,'seconds':time.monotonic()-start};Path('work/3155_conditional7_model_family_matching.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
