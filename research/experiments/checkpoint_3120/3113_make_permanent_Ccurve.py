from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_II_C_curve_complete';bundle=Path('research_inputs')/(slug+'_witness.json.gz');shutil.copy2('work/3112_Ccurve_witness.json.gz',bundle)
fam=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers.json').read_text())['family_input'];d={'scope':'ENTIRE original third curve9y³-2x²y²-xy+1=0. yunit,xi=xy,eta=y³=(2xi-1)(xi+1)/9. FixedprojectionAScounts0atxi2,2atxi0,1otherwise. AllASare knownB(x=xi/y,r=(xi-2)/(3y))forxi!=2 plus extraAy atxi0,eta=-1/9. Bisoiffxi equal, extraAy oneclassdisjointallB, allAutGm per fixedscalarNakayamasign. D0/L/Cboundarycompletelycovered; genericoriginalchart/globalAS4remainopen.','conditional_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction.py','conditional_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction.json','cubic_verifier':'code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.py','cubic_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json','arithmetic_helper':'code/exact_Ccurve_parameter_polynomial.py','witness_bundle':str(bundle),'family_input':fam,'proved_AS_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS_certificate.json','proved_moduli_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_canonical_moduli_certificate.json','axis_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_y_line_complete_certificate.json','zero_chart_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_u11zero_complete_certificate.json','discriminant_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_curve_complete_certificate.json','L_curve_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_L_curve_complete_certificate.json','axis_separation_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_SIMULTANEOUS_SURFACE_UNIFORM_AS.tex','axis_classification_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_II_Y_LINE_COMPLETE.tex'}
for key,value in list(d.items()):
 if key!='scope':d[key+'_sha256']=hashlib.sha256(Path(value).read_bytes()).hexdigest()
ip=Path('research_inputs')/(slug+'.json');ip.write_text(json.dumps(d,indent=2)+'\n')
p=Path('work/3089_fresh_original_Lcurve_complete.py').read_text();p=p[:p.index('cover_denominators=[]')];p=p.replace('exact_Lcurve_parameter_polynomial import make_Lcurve_Laurent_space','exact_Ccurve_parameter_polynomial import make_Ccurve_Laurent_space').replace('make_Lcurve_Laurent_space(ctx)','make_Ccurve_Laurent_space(ctx)');p=p.replace("sys.path.insert(0,'code');sys.set_int_max_str_digits(0)","ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'));sys.set_int_max_str_digits(0)");keys=[k for k in d if k!='scope'and not k.endswith('_sha256')];p=p.replace('start=time.monotonic();root=Path.cwd()',"SLUG='"+slug+"'\nstart=time.monotonic();root=ROOT;ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())\nfor key in "+repr(keys)+":assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']\nfor key in ['proved_AS_dependency','proved_moduli_dependency','axis_dependency','zero_chart_dependency','discriminant_dependency','L_curve_dependency']:assert json.loads((ROOT/literal[key]).read_text())['status'].startswith('PASS')\nassert json.loads((ROOT/literal['axis_dependency']).read_text())['fixed_nonzero_z_AS_classes_per_sign']=='3 if z³ not in {-1,-1/9}; 2 otherwise'\nassert json.loads((ROOT/literal['zero_chart_dependency']).read_text())['all_AS_in_original_zero_chart']=='Exactly the known Ay family at x=0, all y; no AS target for x nonzero.'")
p=p.replace("with gzip.open('work/3088_Lcurve_witness.json.gz','rt')as st:w=json.load(st)","with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:w=json.load(st)\nassert w['projection_prefix']==616 and w['all_three_localization_slots_are_real'] and w['parameter_units']==['xi','2xi-1','xi+1','xi-2']")
p=p.replace("def discriminant(p):return p.compose(*(list(g[:12])+[xi,xi-1]))","def discriminant(p):return p.compose(*(list(g[:12])+[xi,(2*xi-1)*(xi+1)/9]))")
p=p.replace("(xi-1,descriptor['xi_minus1_power_removed']),(xi-2,descriptor['xi_minus2_power_removed'])","(2*xi-1,descriptor['two_xi_minus1_power_removed']),(xi+1,descriptor['xi_plus1_power_removed']),(xi-2,descriptor['xi_minus2_power_removed'])")
p=p.replace('assert len(basis)==621','assert len(basis)==617');a=p.index("P=Laurent(discriminant(base['native']['SS']));forms=");b=p.index(';targets=[]',a);p=p[:a]+"Eta=(2*xi-1)*(xi+1)/9;P=Laurent(discriminant(base['native']['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-xi)*g[9]+2*(Eta+xi)*S,g[4]-g[10]+2*g[9]+(xi+Eta)*S,g[7]-g[10]-2*g[9]-3*xi*S,g[8]-(xi-3)*g[9]-(2*Eta-3*xi)*S,g[9]+(xi+1)*S/3]"+p[b:];p=p.replace('assert 0<=j<len(basis);row=row-scalar(c)*basis[j]','assert 0<=j<w[\'projection_prefix\'];row=row-scalar(c)*basis[j]')
p+='''unit_factors=[xi,2*xi-1,xi+1,xi-2];unclean_pool=[];clean_pool=[]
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
report={'status':'PASS_COMPLETE_ORIGINAL_FORM_II_C_CURVE_AS_AND_ISOMORPHISM_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fixed_projection_AS_counts':{'xi_equals_2':0,'xi_equals_0':2,'otherwise_with_eta_unit':1},'B_isomorphism_invariant':'xi=xy','extra_A_class':'Ay with eta=y³=-1/9, oneclassdisjointallB','all_graded_automorphisms':'Gm','original_kernel_identities':792,'original_sources':964,'necessary_rows':617,'projection_rows':616,'full_polynomial_cover_identities':12,'unit_parameter_covers':6,'integer_residual_pool_rows':68,'restricted_sources':840,'restricted_rows':66,'additional_P_linear_model_coordinates':5,'model_original_Pfaffians_zero':495,'model_P_unit':True,'all12_original_family_coordinates_match_mod_cubic':True,'denominator_resultant_norm_unit_checks':denominator_norm_count,'model_coordinates':w['model_coordinates'],'native_P_at_scaled_point':str(Pscaled),'full_D_L_C_boundary_covered':True,'generic_original_nonzero_chart_coverage_claimed':False,'external_CAS_or_sampling_or_matrix_solver_at_replay':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
''';p=p.replace('FRESH_ORIGINAL_SIX_LCURVE_P_LINEAR_RESIDUALS_PASS','FRESH_ORIGINAL_SIX_CCURVE_P_LINEAR_RESIDUALS_PASS').replace('FRESH_LCURVE_NECESSARY_ROW_PASS','FRESH_CCURVE_NECESSARY_ROW_PASS').replace('FRESH_ORIGINAL964_LCURVE_NECESSARY_SOURCES_PASS','FRESH_ORIGINAL964_CCURVE_NECESSARY_SOURCES_PASS');p='''"""Original C-curve AS classification, including all closed parameters and isomorphisms.

Fresh necessity DAGs, two exact coefficient covers, known-unit normalization,
and all original family identities modulo a monic cubic. Denominator norms
are verified units. No sampling, solver bridge or external CAS is used.
"""\n'''+p;assert 'work/'not in p
(Path('code')/('verify_'+slug+'.py')).write_text(p);print('PERMANENT_CCURVE_PREPARED',bundle.stat().st_size)
