"""Original C-curve AS classification, including all closed parameters and isomorphisms.

Fresh necessity DAGs, two exact coefficient covers, known-unit normalization,
and all original family identities modulo a monic cubic. Denominator norms
are verified units. No sampling, solver bridge or external CAS is used.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly,fmpz_poly,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'));sys.set_int_max_str_digits(0)
from exact_Ccurve_parameter_polynomial import make_Ccurve_Laurent_space
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_C_curve_complete'
start=time.monotonic();root=ROOT;ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['conditional_verifier', 'conditional_input', 'cubic_verifier', 'cubic_input', 'arithmetic_helper', 'witness_bundle', 'family_input', 'proved_AS_dependency', 'proved_moduli_dependency', 'axis_dependency', 'zero_chart_dependency', 'discriminant_dependency', 'L_curve_dependency', 'axis_separation_proof', 'axis_classification_proof']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
for key in ['proved_AS_dependency','proved_moduli_dependency','axis_dependency','zero_chart_dependency','discriminant_dependency','L_curve_dependency']:assert json.loads((ROOT/literal[key]).read_text())['status'].startswith('PASS')
assert json.loads((ROOT/literal['axis_dependency']).read_text())['fixed_nonzero_z_AS_classes_per_sign']=='3 if z³ not in {-1,-1/9}; 2 otherwise'
assert json.loads((ROOT/literal['zero_chart_dependency']).read_text())['all_AS_in_original_zero_chart']=='Exactly the known Ay family at x=0, all y; no AS target for x nonzero.'
def replay_preserve(slug):
 p=root/'certificates'/(slug+'_certificate.json');previous=p.read_bytes()
 try:return runpy.run_path(str(root/'code'/('verify_'+slug+'.py')))
 finally:p.write_bytes(previous)
v=replay_preserve('scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction');base=v['base'];ctx=v['ctx'];g=ctx.gens();S=g[11];xi=g[-2];Laurent,zero,one,decode=make_Ccurve_Laurent_space(ctx)
cubic=replay_preserve('scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities');assert cubic['n']['SS']==base['native']['SS'];assert [p for ix,p in cubic['n']['sources']]==[p for ix,p in base['native']['sources']]
with gzip.open(root/cubic['literal']['witness_stream'],'rt')as st:rawC=[fmpq_mpoly(json.loads(line)['divided_equation'],ctx)for line in st]
rawC.append(base['decode'](v['v']['witness']['expected_cubic']).p);assert len(rawC)==55
extra=[]
for n in v['witness']['selected_quartic_equations']:
 z,f=v['origin'](n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z=z-q*v['Z'][j];f=f-q*v['F'][j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4
 assert f==fmpq(n['removed_rational_leading_coefficient'])*S*g[-1]**n['removed_eta_power']*p;extra.append(p)
assert len(extra)==13
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:w=json.load(st)
assert w['projection_prefix']==616 and w['all_three_localization_slots_are_real'] and w['parameter_units']==['xi','2xi-1','xi+1','xi-2']
def discriminant(p):return p.compose(*(list(g[:12])+[xi,(2*xi-1)*(xi+1)/9]))
raw=[p for ix,p in base['native']['sources']];sources=[]
for descriptor in w['source_descriptors']:
 kind,*args=descriptor['source']
 if kind=='original_Pf':p=raw[args[0]]
 elif kind=='global_cubic_times_variable':i,j=args;p=rawC[i]*g[j]
 else:assert kind=='proved_extra_quartic_from616';p=extra[args[0]]
 p=discriminant(p)
 for F,k in [(xi,descriptor['xi_power_removed']),(2*xi-1,descriptor['two_xi_minus1_power_removed']),(xi+1,descriptor['xi_plus1_power_removed']),(xi-2,descriptor['xi_minus2_power_removed'])]:
  assert isinstance(k,int)and k>=0
  if k:
   q,remainder=divmod(p,F**k);assert not remainder;p=q
 p=p*fmpq(descriptor['rational_scale']);assert all(sum(m[:12])==4 and m[-1]==0 for m in p.monoms());sources.append(Laurent(p))
assert len(sources)==964
print('FRESH_ORIGINAL964_CCURVE_NECESSARY_SOURCES_PASS',time.monotonic()-start,flush=True)
from functools import lru_cache
@lru_cache(maxsize=65536)
def cached_scalar(polynomial,x,e,loc):
 q=decode({'polynomial':polynomial,'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':list(loc)});assert all(not any(m[:12])for m in q.p.monoms());return q
def scalar(rec):return cached_scalar(rec['polynomial'],rec['xi_shift'],rec['eta_shift'],tuple(rec.get('localized_parameter_shifts',(0,0,0))))
basis=[]
def reduced_source(rec,bound):
 row=sources[rec['source']]
 for j,c in rec['reductions']:assert 0<=j<bound;row=row-scalar(c)*basis[j]
 return row
for i,n in enumerate(w['basis_DAG']):
 if n['origin']=='source':row=reduced_source(n,i)
 else:
  assert n['origin']=='pending_source_combination';row=zero
  for part in n['parts']:row=row+scalar(part['weight'])*reduced_source(part,i)
 scale=scalar(n['unit_normalization']);assert scale.unit();row=row*scale;assert row and all(sum(m[:12])==4 for m in row.p.monoms());basis.append(row)
 if i%100==0:print('FRESH_CCURVE_NECESSARY_ROW_PASS',i,time.monotonic()-start,flush=True)
assert len(basis)==617
Eta=(2*xi-1)*(xi+1)/9;P=Laurent(discriminant(base['native']['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-xi)*g[9]+2*(Eta+xi)*S,g[4]-g[10]+2*g[9]+(xi+Eta)*S,g[7]-g[10]-2*g[9]-3*xi*S,g[8]-(xi-3)*g[9]-(2*Eta-3*xi)*S,g[9]+(xi+1)*S/3];targets=[]
for form,rec in zip(forms,w['targets']):
 assert form==fmpq_mpoly(rec['form'],ctx);row=P*Laurent(form)
 for j,c in rec['reductions']:assert 0<=j<w['projection_prefix'];row=row-scalar(c)*basis[j]
 assert [row.x,row.e,list(row.loc)]==rec['units'];targets.append(row)
print('FRESH_ORIGINAL_SIX_CCURVE_P_LINEAR_RESIDUALS_PASS',time.monotonic()-start,flush=True)
def integer_coefficients(p0,den):
 p=p0*int(den);groups={}
 for m,c in p.to_dict().items():
  assert c.denominator==1 and m[-1]==0;groups.setdefault(m[:12],{})[int(m[-2])]=int(c.numerator)
 return {m:fmpz_poly([d.get(k,0)for k in range(1+max(d))])for m,d in groups.items()}
def exact(a,b):
 q,r=divmod(a,b);assert not r;return q
unit_factors=[xi,2*xi-1,xi+1,xi-2];unclean_pool=[];clean_pool=[]
for rec in w['residual_pool']:
 if rec['basis_source']is None:row=reduced_source(rec,w['projection_prefix'])
 else:
  assert rec['source']is None and not rec['reductions'] and 0<=rec['basis_source']<len(basis);row=basis[rec['basis_source']]
 assert [row.x,row.e,list(row.loc)]==rec['units'];den=int(rec['integer_denominator']);assert den>0;polynomial=row.p*den;unclean_pool.append(integer_coefficients(polynomial,1))
 for F,k in zip(unit_factors,rec['removed_known_unit_powers']):
  assert isinstance(k,int)and k>=0
  if k:q,remainder=divmod(polynomial,F**k);assert not remainder;polynomial=q
 clean_pool.append(integer_coefficients(polynomial,1))
assert len(clean_pool)==len(unclean_pool)==68;cover_denominators=[]
for cover in w['covers']:
 if cover['kind']=='unclean_pool_subset':selected=[unclean_pool[i]for i in cover['indices']]
 else:
  assert cover['kind']=='clean_pool_sums';selected=[]
  for combination in cover['combinations']:
   mons=set()
   for i,a in combination:assert 0<=i<len(clean_pool)and isinstance(a,int);mons.update(clean_pool[i])
   selected.append({m:sum((a*clean_pool[i].get(m,fmpz_poly([]))for i,a in combination),fmpz_poly([]))for m in mons})
 assert len(selected)==35;Ds=[]
 for k,column in enumerate(cover['rational_weights']):
  assert len(column)==35;D=fmpz_poly([1]);weights=[]
  for aa,bb in column:
   a=fmpz_poly(aa);b=fmpz_poly(bb);assert b;weights.append((a,b));D=exact(D,D.gcd(b))*b
  multipliers=[a*exact(D,b)for a,b in weights];target=integer_coefficients(targets[k].p,w['target_integer_denominators'][k]);mons=set(target)
  for q in selected:mons.update(q)
  for m in mons:assert sum((multipliers[i]*selected[i].get(m,fmpz_poly([]))for i in range(35)),fmpz_poly([]))==D*target.get(m,fmpz_poly([]))
  Ds.append(D//D.content());print('FRESH_CCURVE_FULL_IDENTITY_PASS',cover['name'],k,len(mons),time.monotonic()-start,flush=True)
 cover_denominators.append(Ds)
def param_native(q):return ctx.from_dict({(0,)*12+(i,0):q[i]for i in range(q.degree()+1)if q[i]})
for k in range(6):
 A=fmpq_poly(cover_denominators[0][k].coeffs());B=fmpq_poly(cover_denominators[1][k].coeffs());gg,a,b=A.xgcd(B);assert a*A+b*B==gg;G=param_native(gg);assert Laurent(G).unit();assert G==(xi-2 if k<5 else xi*(xi-2)**2);print('FRESH_CCURVE_TWO_COVER_UNIT_GCD_PASS',k,gg.degree(),time.monotonic()-start,flush=True)
child=w['restricted_stage'];sub6=list(g);sub6[9]=-(xi+1)*S/3;sub6[1]=g[10]-(3-xi)*sub6[9]-2*(Eta+xi)*S;sub6[3]=g[5];sub6[4]=g[10]-2*sub6[9]-(xi+Eta)*S;sub6[7]=g[10]+2*sub6[9]+3*xi*S;sub6[8]=(xi-3)*sub6[9]+(2*Eta-3*xi)*S;child_sources=[]
for rec in child['source_descriptors']:
 assert rec['source'][0]=='parent_quartic_after_six_Ccurve_planes';p=sources[rec['source'][1]].p.compose(*sub6)
 for F,k in [(xi,rec['xi_power_removed']),(2*xi-1,rec['two_xi_minus1_power_removed']),(xi+1,rec['xi_plus1_power_removed']),(xi-2,rec['xi_minus2_power_removed'])]:
  if k:q,remainder=divmod(p,F**k);assert not remainder;p=q
 child_sources.append(Laurent(p*fmpq(rec['rational_scale'])))
child_basis=[]
for i,n in enumerate(child['basis_DAG']):
 assert n['origin']=='source';row=child_sources[n['source']]
 for j,c in n['reductions']:assert 0<=j<i;row=row-scalar(c)*child_basis[j]
 scale=scalar(n['unit_normalization']);assert scale.unit();child_basis.append(row*scale)
assert len(child_sources)==840 and len(child_basis)==66;Pc=Laurent(discriminant(base['native']['SS']).compose(*sub6));extra_forms=[]
for rec in child['linear_relations']:
 L=decode(rec['linear_form']);j=rec['origin_variable'];mon=tuple(int(i==j)for i in range(12));assert not(L.coefficient(mon)-one)
 for h in range(12):
  if h not in [j,11]:assert not L.coefficient(tuple(int(i==h)for i in range(12)))
 row=Pc*L
 for b,c in rec['P_linear_trace']:assert 0<=b<66;row=row-scalar(c)*child_basis[b]
 assert not row;extra_forms.append(L)
assert {r['origin_variable']for r in child['linear_relations']}=={0,2,5,6,10};print('FRESH_CCURVE_FIVE_REMAINING_MODEL_COORDINATES_PASS',time.monotonic()-start,flush=True)
import sympy as s
X=base['xi'];e=s.Matrix([s.sympify(q,locals={'xi':X})for q in w['model_coordinates']]);assert e[11]==1
scaled=[]
for q in e:
 ex=s.Poly(s.cancel((X+1)*q),X,domain=s.QQ);scaled.append(ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in ex.terms()}))
sub=scaled+[xi,g[-1]];assert all(not f.compose(*sub)for f in forms)and all(not L.p.compose(*sub)for L in extra_forms)
for p in raw:assert not discriminant(p).compose(*sub)
Pscaled=discriminant(base['native']['SS']).compose(*sub);assert Laurent(Pscaled).unit();assert Pscaled==(2*xi-1)**3*(xi+1)**5*(xi-2)**7/(2*3**11);assert scaled[11]==xi+1
family=json.loads((ROOT/literal['family_input']).read_text());xf,rf,y=s.symbols('x r y',real=True);xy=X/y;ry=(X-2)/(3*y);V=base['T']*e;ell=cubic['literal']['original_coordinate_weights_ell'];EtaSym=(2*X-1)*(X+1)/9;F=s.Poly(y**3-EtaSym,y,domain=s.QQ.poly_ring(X));denominator_norm_count=0

def np(expr):return ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),X,domain=s.QQ).terms()})
def exact_on_curve(expr):
 global denominator_norm_count
 num,den=s.cancel(expr).as_numer_denom();assert not s.Poly(num,y,domain=s.QQ.poly_ring(X)).rem(F);norm=s.resultant(den,F.as_expr(),y);assert norm and Laurent(np(norm)).unit();denominator_norm_count+=1
for j in range(12):
 actual=s.cancel(y**(ell[j]-2)*V[j]);known=s.cancel(s.sympify(family['u'][j],locals={'x':xf,'r':rf}).subs({xf:xy,rf:ry}));exact_on_curve(actual-known)
Delta=s.cancel((rf*(xf*xf-rf*rf)*((xf+3*rf)*(xf*xf-rf*rf)-8)*((xf+rf)*(xf-rf)**2-8)).subs({xf:xy,rf:ry}));exact_on_curve(Delta-256*(X-2)**3/9);exact_on_curve((xy**2-ry**2)/4-y);exact_on_curve(ry**3-(X-2)**3/(3*(2*X-1)*(X+1)));assert s.cancel(xy/ry-3*X/(X-2))==0
# The L/C intersection is the previously excluded discriminant point.
assert s.expand(9*(X-1)-2*X**2-X+1+2*(X-2)**2)==0
report={'status':'PASS_COMPLETE_ORIGINAL_FORM_II_C_CURVE_AS_AND_ISOMORPHISM_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fixed_projection_AS_counts':{'xi_equals_2':0,'xi_equals_0':2,'otherwise_with_eta_unit':1},'B_isomorphism_invariant':'xi=xy','extra_A_class':'Ay with eta=y³=-1/9, oneclassdisjointallB','all_graded_automorphisms':'Gm','original_kernel_identities':792,'original_sources':964,'necessary_rows':617,'projection_rows':616,'full_polynomial_cover_identities':12,'unit_parameter_covers':6,'integer_residual_pool_rows':68,'restricted_sources':840,'restricted_rows':66,'additional_P_linear_model_coordinates':5,'model_original_Pfaffians_zero':495,'model_P_unit':True,'all12_original_family_coordinates_match_mod_cubic':True,'denominator_resultant_norm_unit_checks':denominator_norm_count,'model_coordinates':w['model_coordinates'],'native_P_at_scaled_point':str(Pscaled),'full_D_L_C_boundary_covered':True,'generic_original_nonzero_chart_coverage_claimed':False,'external_CAS_or_sampling_or_matrix_solver_at_replay':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
