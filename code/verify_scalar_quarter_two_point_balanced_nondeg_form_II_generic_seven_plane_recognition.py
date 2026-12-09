"""All closed-point recognition under SEVEN EXPLICIT PLANE HYPOTHESES.

Rebuild original kernel and necessary equations, verify parameter identities on
an open set, five rational curves and eleven exact number-field fibers. No CAS,
sampling, scratch input or unproved global plane necessity is used.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys,re
import sympy as s
from flint import fmpq,fmpq_mpoly,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['strict_cubic_verifier','strict_cubic_input','quartic_bundle','witness_bundle','arithmetic_helper','family_input','cubic_input','proved_AS_dependency','proved_moduli_dependency']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
for key in ['proved_AS_dependency','proved_moduli_dependency']:assert json.loads((ROOT/literal[key]).read_text())['status'].startswith('PASS')
cp=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation_certificate.json';previous=cp.read_bytes()
try:v=runpy.run_path(str(ROOT/literal['strict_cubic_verifier']))
finally:cp.write_bytes(previous)
base=v['v'];ctx=base['ctx'];g=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);Xi,Eta=g[-2:];S=g[11]
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:w=json.load(st)
with gzip.open(ROOT/literal['quartic_bundle'],'rt')as st:quartic=json.load(st)
assert quartic['quartic_Pf_source_common_eta_power']==base['K'] and quartic['quartic_Pf_source_normalizations']==[[ep,str(lc)]for ep,lc in base['normal']]
Z=[];F=[]
def origin(n):
 if n['origin']=='original_Pf':return base['rsource'][n['source']],base['fsource'][n['source']]
 i,j=n['parents'];a=fmpq_mpoly(n['first_multiplier'],ctx);b=fmpq_mpoly(n['second_multiplier'],ctx);return a*Z[i]+b*Z[j],a*F[i]+b*F[j]
for i,n in enumerate(quartic['quartic_source_basis_DAG']):
 z,f=origin(n)
 for j,p in n['reductions']:assert 0<=j<i;q=fmpq_mpoly(p,ctx);z-=q*Z[j];f-=q*F[j]
 co=fmpq(n['monic_divisor']);z=z/co;f=f/co;assert z and z.leading_coefficient()==1
 assert ctx.from_dict({m:c for m,c in f.to_dict().items()if m[11]==0})==Eta**base['K']*z;Z.append(z);F.append(f)
extra=[]
for n in quartic['selected_quartic_equations']:
 z,f=origin(n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z-=q*Z[j];f-=q*F[j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4
 assert f==fmpq(n['removed_rational_leading_coefficient'])*S*Eta**n['removed_eta_power']*p;extra.append(p)
assert len(extra)==13 and len(w['old_cubic_rows'])==len(base['B'])==16
for record,b in zip(w['old_cubic_rows'],base['B']):assert base['decode'](record)==b
C=[fmpq_mpoly(r['polynomial'],ctx)for r in w['old_cubic_rows']]+[base['decode'](v['witness']['expected_cubic']).p]
PF15=[p for ix,p in base['native']['sources']if tuple(ix[:6])==tuple(range(6))];assert len(PF15)==15
print('FRESH_ORIGINAL792_KERNEL_495PF_17C_13Q_PASS',time.monotonic()-start,flush=True)
xi,eta,t,rho=s.symbols('xi eta t rho',real=True)
E=[s.cancel(s.sympify(c,locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t))for c in w['model']]
def param(expr):return ctx.from_dict({(0,)*9+(int(m[0]),0,0,int(m[1]),int(m[2])):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),t,xi,eta,domain=s.QQ).terms()})
sub=[param(q)if j!=0 else g[0]+param(eta*q)for j,q in enumerate(E)];sub[2]+=g[2];sub[5]+=g[5];sub[3]=sub[5];assert sub[9]==g[9]and sub[11]==1;sub+=list(g[-2:])
Phi=[g[3]-g[5],g[1]-g[10]+(3-Xi)*g[9]+2*(Eta+Xi)*S,g[4]-g[10]+2*g[9]+(Xi+Eta)*S,g[7]-g[10]-2*g[9]-3*Xi*S,g[8]-(Xi-3)*g[9]-(2*Eta-3*Xi)*S,2*g[6]-(3*Eta+2*Xi-1)*g[9]-(2*Xi**2-Xi-2*Eta)*S,2*g[10]-(Xi+2)*g[9]-(2*Xi-Eta-1)*S]
assert all(not p.compose(*sub)for p in Phi)
def rescale(p):
 K=max(0,max(int(m[0]-m[-1])for m in p.monoms()));return ctx.from_dict({m[:-1]+(int(m[-1]+K-m[0]),):c for m,c in p.to_dict().items()}),K
def normalized(p):
 mon=p.term_content().monoms()[0];p=p//(Xi**int(mon[-2])*Eta**int(mon[-1]));return p/p.leading_coefficient()
polys=[];seen=set()
for p in PF15+C+extra:
 pp,k=rescale(p);pp=pp.compose(*sub)
 if not pp:continue
 pp=normalized(pp)
 if str(pp)not in seen:seen.add(str(pp));polys.append(pp)
PP,pk=rescale(base['native']['SS']);P=normalized(PP.compose(*sub));sources=polys+[S*P-1];Q=g[9]**2+Xi*g[9]+Eta;targets=[g[0],g[2],g[5],Q]
def poly(text):return fmpq_mpoly(re.sub(r'\bhh\b','v11',text),ctx)
def exact(a,b):q,r=divmod(a,b);assert not r;return q
assert len(polys)==45 and sources==[poly(p)for p in w['generic']['source_polynomials']] and targets==[poly(p)for p in w['generic']['target_polynomials']]
Laurent,lzero,lone,decode=make_DLC_Laurent_space(ctx)
def decoded(r):r=dict(r);r['polynomial']=re.sub(r'\bhh\b','v11',r['polynomial']);return decode(r)
hs=[2*Xi-1,2*Xi-3*Eta-1,Xi*Eta+2*Xi-5*Eta-1,2*Xi**2-Xi*Eta-Xi-4*Eta,9*Xi**2-5*Xi*Eta-21*Xi+4*Eta+12]
assert len(w['generic']['identities'])==4
for j,identity in enumerate(w['generic']['identities']):
 H=poly(identity['multiplier']);answer=lzero
 for i,r in identity['weights']:answer=answer+decoded(r)*Laurent(sources[i])
 assert not(answer-Laurent(H*targets[j]));expectedH=one
 for a,h in enumerate(hs):
  if a!=2 or j in (0,2):expectedH*=h
 assert H/H.leading_coefficient()==expectedH/expectedH.leading_coefficient()
print('GENERIC_FOUR_IDENTITIES_WITH_EXPLICIT_FIVE_CURVE_EXCEPTIONS_PASS',time.monotonic()-start,flush=True)
Fp=Xi*Eta*(Xi**2-4*Eta)*(Eta-Xi+1)*(9*Eta-2*Xi**2-Xi+1)
cases=[(None,None),((2*Xi-1)/3,one),(-(2*Xi-1),Xi-5),(Xi*(2*Xi-1),Xi+4),(3*(3*Xi-4)*(Xi-1),5*Xi-4)]
def curve(p,n,d):
 if n is None:subs=list(g);subs[-2]=ctx.constant(fmpq(1,2));return p.compose(*subs)
 power=int(p.degrees()[-1]);groups={}
 for m,c in p.to_dict().items():groups.setdefault(int(m[-1]),{})[m[:-1]+(0,)]=c
 return sum((ctx.from_dict(dd)*n**ae*d**(power-ae)for ae,dd in groups.items()),zero)
def parameter_only(p):return all(not any(m[:12])for m in p.monoms())
def supported(p,B):
 assert p and parameter_only(p)
 while p.total_degree()>0:
  q=p.gcd(B)
  if q.total_degree()==0:return False
  p=exact(p,q)
 return True
finite_count=0
for cdata,(n,d),h in zip(w['curve_data'],cases,hs):
 name=cdata['curve'];k=13 if n is None else 12
 if n is not None:
  assert n.gcd(d).total_degree()==0
  assert not curve(h,n,d)
 else:assert not curve(h,n,d)
 expected=[curve(p,n,d)for p in polys];indices=[i for i,p in enumerate(expected)if p];ss=[expected[i]for i in indices]+[S*curve(P,n,d)-1];tt=[g[0],g[2],g[5],curve(Q,n,d)]
 assert indices==cdata['surviving_original_generator_indices'] and ss==[poly(p)for p in cdata['source_polynomials']] and tt==[poly(p)for p in cdata['target_polynomials']]
 B=curve(Fp,n,d)*(one if d is None else d);B=B/B.leading_coefficient();assert B==poly(cdata['unit_polynomial_B'])
 finite=[];assert len(cdata['identities'])==4
 for j,identity in enumerate(cdata['identities']):
  H=poly(identity['multiplier']);den=one;weights=[]
  for r in identity['weights']:
   ud=poly(r['unit_denominator']);assert supported(ud,B);den=exact(den,den.gcd(ud))*ud;weights.append((r['source'],poly(r['numerator']),ud))
  answer=sum((rn*exact(den,ud)*ss[i]for i,rn,ud in weights),zero);assert answer==den*H*tt[j]
  co,fac=H.factor()
  for f,e in fac:
   f=f/f.leading_coefficient()
   if f not in finite:finite.append(f)
 fdata=[r for r in w['finite_data']if r['curve']==name];assert len(fdata)==len(finite) and len({str(poly(r['irreducible_factor']))for r in fdata})==len(finite)
 for r in fdata:
  f=poly(r['irreducible_factor']);assert f in finite and f.gcd(B).total_degree()==0 and parameter_only(f)
  assert all(not any(m[j]for j in range(14)if j!=k)for m in f.monoms())
  assert len(r['target_weight_records'])==4
  co,fac=f.factor();assert len(fac)==1 and fac[0][1]==1 and int(f.degrees()[k])==r['degree']
  ssf=[p%f for p in ss];ttf=[p%f for p in tt];assert ssf==[poly(p)for p in r['source_polynomials_mod_minpoly']] and ttf==[poly(p)for p in r['target_polynomials_mod_minpoly']]
  for j,records in enumerate(r['target_weight_records']):
   assert records;answer=zero
   for rec in records:answer=(answer+poly(rec['weight_mod_minpoly'])*ssf[rec['source']])%f
   assert not(answer-ttf[j])%f
  finite_count+=1
 print('ALL_CLOSED_CURVE_WITH_FINITE_NUMBERFIELD_FIBERS_PASS',name,len(fdata),time.monotonic()-start,flush=True)
assert finite_count==11
modelzero=list(g)
for j in [0,2,5]:modelzero[j]=zero
expectedP=Eta**2*(Xi+2*g[9])**2*(2*Xi+3*g[9]-1)*(g[9]+1)**4*(g[9]+Xi)/2
assert not(PP.compose(*sub).compose(*modelzero)-Eta**pk*expectedP)%Q
for ix,p in base['native']['sources']:
 pp,k=rescale(p);assert not pp.compose(*sub).compose(*modelzero)%Q
qbase=s.Poly(t*t+xi*t+eta,t,domain=s.QQ.poly_ring(xi,eta));Rho=xi+2*t;A=2*xi+3*t-1;B=t+1;DD=xi**2-4*eta;LLs=eta-xi+1;CC=9*eta-2*xi**2-xi+1
pmodel=s.Poly(eta**2*Rho**2*A*B**4*(t+xi)/2,t,domain=s.QQ.poly_ring(xi,eta)).rem(qbase);u,vv=pmodel.nth(0),pmodel.nth(1);assert s.expand(u*u-xi*u*vv+eta*vv*vv-eta**5*DD**2*CC*LLs**4/4)==0
delta=s.Poly(-256*Rho*A*B,t,domain=s.QQ.poly_ring(xi,eta)).rem(qbase);u,vv=delta.nth(0),delta.nth(1);assert s.expand(u*u-xi*u*vv+eta*vv*vv+65536*DD*CC*LLs)==0
# Match all twelve original coefficients with known AS family, checking
# denominator norms before cancellation of either presentation.
y=s.symbols('y',real=True);Fy=s.Poly(y**3-eta,y,domain=s.QQ.poly_ring(xi,eta,t));Qt=s.Poly(t*t+xi*t+eta,t,domain=s.QQ.poly_ring(xi,eta,y));lit=json.loads((ROOT/literal['cubic_input']).read_text());T=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in lit['compact_change']]);ell=lit['original_coordinate_weights_ell'];V=T*s.Matrix(E);fam=json.loads((ROOT/literal['family_input']).read_text());fx,fr=s.symbols('x r',real=True);xv=xi/y;rv=Rho/y
from functools import lru_cache
@lru_cache(maxsize=None)
def denominator_norm(den):
 py=s.Poly(den,y,domain=s.QQ.poly_ring(xi,eta,t)).rem(Fy);a,b,c=[py.nth(i)for i in range(3)];ny=s.expand(a**3+eta*b**3+eta**2*c**3-3*eta*a*b*c);pt=s.Poly(ny,t,domain=s.QQ.poly_ring(xi,eta)).rem(qbase);u,vv=pt.nth(0),pt.nth(1);norm=s.expand(u*u-xi*u*vv+eta*vv*vv);np=ctx.from_dict({(0,)*12+tuple(map(int,m)):fmpq(str(c))for m,c in s.Poly(norm,xi,eta,domain=s.QQ).terms()});assert norm and Laurent(np).unit();return norm
def regular(expr):
 num,den=s.cancel(expr).as_numer_denom();denominator_norm(den);return num,den
for j in range(12):
 actual=s.cancel(y**(ell[j]-2)*V[j]);known=s.cancel(s.sympify(fam['u'][j],locals={'x':fx,'r':fr}).subs({fx:xv,fr:rv}));regular(actual);regular(known);num,den=regular(actual-known);r1=s.Poly(num,y,domain=s.QQ.poly_ring(xi,eta,t)).rem(Fy).as_expr();assert not s.Poly(r1,t,domain=s.QQ.poly_ring(xi,eta,y)).rem(Qt)
Df=fr*(fx*fx-fr*fr)*((fx+3*fr)*(fx*fx-fr*fr)-8)*((fx+fr)*(fx-fr)**2-8)
for expr in [(xv*xv-rv*rv)/4-y,Df.subs({fx:xv,fr:rv})+256*Rho*A*B]:
 num,den=regular(expr);r1=s.Poly(num,y,domain=s.QQ.poly_ring(xi,eta,t)).rem(Fy).as_expr();assert not s.Poly(r1,t,domain=s.QQ.poly_ring(xi,eta,y)).rem(Qt)
report={'status':'PASS_ALL_CLOSED_GENERIC_SEVEN_PLANE_CONDITIONAL_RECOGNITION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'global_cubic_necessities':17,'global_quartic_ancestors':len(Z),'global_quartic_necessities':13,'conditional_generators':len(polys),'generic_cleared_identities':4,'rational_parameter_curves':5,'curve_cleared_identities':20,'exact_numberfield_fibers':finite_count,'numberfield_target_identities':4*finite_count,'numberfield_degrees':sorted(r['degree']for r in w['finite_data']),'all_closed_parameter_values_covered_under_seven_plane_hypotheses':True,'all495_model_Pfaffians_mod_quadratic':True,'norm_native_P':'eta^5*D^2*C*L^4/4','norm_family_Delta':'-65536*D*C*L','original_family_coefficient_matches':12,'separate_denominator_norm_checks':denominator_norm.cache_info().currsize,'fixed_projection_AS_classes_per_scalar_sign':2,'all_automorphism_groups':'Gm, by proved AS family classification','seven_plane_necessity_proved':False,'generic_original_coverage_proved':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
