from pathlib import Path
p=Path('work/3067_fresh_original_D0_curve_empty.py').read_text();p=p[:p.index('cover_denominators=[]')];p=p.replace('exact_discriminant_parameter_polynomial import make_discriminant_Laurent_space','exact_Lcurve_parameter_polynomial import make_Lcurve_Laurent_space').replace('make_discriminant_Laurent_space(ctx)','make_Lcurve_Laurent_space(ctx)');a=p.index('def discriminant(p):');b=p.index("raw=[p for ix,p in base['native']['sources']]",a);p=p[:a]+"def discriminant(p):return p.compose(*(list(g[:12])+[xi,xi-1]))\n"+p[b:];p=p.replace('work/3063_D0_five_plane_witness.json.gz','work/3088_Lcurve_witness.json.gz');p=p.replace("(xi-2,descriptor['xi_minus2_power_removed']),(xi+2,descriptor['xi_plus2_power_removed'])","(xi-1,descriptor['xi_minus1_power_removed']),(xi-2,descriptor['xi_minus2_power_removed'])");p=p.replace('assert len(basis)==632','assert len(basis)==621');a=p.index("P=Laurent(discriminant(base['native']['SS']));forms=");b=p.index(';targets=[]',a);p=p[:a]+"P=Laurent(discriminant(base['native']['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-xi)*g[9]+2*(2*xi-1)*S,g[4]-g[10]+2*g[9]+(2*xi-1)*S,g[7]-g[10]-2*g[9]-3*xi*S,g[8]-(xi-3)*g[9]+(xi+2)*S,g[9]+(xi-1)*S]"+p[b:];p=p.replace('def integer_coefficients(row,den):\n p=row.p*int(den);groups={}','def integer_coefficients(p0,den):\n p=p0*int(den);groups={}')
p+='''cover_denominators=[]
for cover in w['covers']:
 selected=[]
 for rec in cover['rows']:
  if rec['kind']=='direct':
   row=reduced_source(rec,len(basis));assert [row.x,row.e,list(row.loc)]==rec['units'];polynomial=row.p
  else:
   assert rec['kind']=='sum_polynomial_representatives';polynomial=ctx.constant(0)
   for part in rec['parts']:
    row=reduced_source(part,len(basis));assert [row.x,row.e,list(row.loc)]==part['units'];assert isinstance(part['weight'],int);polynomial+=part['weight']*row.p
  selected.append(integer_coefficients(polynomial,rec['integer_denominator']))
 Ds=[]
 for k,column in enumerate(cover['rational_weights']):
  assert len(column)==len(selected)==28;D=fmpz_poly([1]);weights=[]
  for aa,bb in column:
   a=fmpz_poly(aa);b=fmpz_poly(bb);assert b;weights.append((a,b));D=exact(D,D.gcd(b))*b
  multipliers=[a*exact(D,b)for a,b in weights];target=integer_coefficients(targets[k].p,cover['target_integer_denominators'][k]);mons=set(target)
  for d in selected:mons.update(d)
  for m in mons:assert sum((multipliers[i]*selected[i].get(m,fmpz_poly([]))for i in range(28)),fmpz_poly([]))==D*target.get(m,fmpz_poly([]))
  Ds.append(D//D.content());print('FRESH_LCURVE_FULL_IDENTITY_PASS',cover['name'],k,len(mons),time.monotonic()-start,flush=True)
 cover_denominators.append(Ds)
def param_native(q):return ctx.from_dict({(0,)*12+(i,0):q[i]for i in range(q.degree()+1)if q[i]})
for k in range(6):
 polys=[fmpq_poly(Ds[k].coeffs())for Ds in cover_denominators];gg=fmpq_poly([]);coeffs=[]
 for H in polys:
  gg2,a,b=gg.xgcd(H);coeffs=[a*c for c in coeffs]+[b];gg=gg2
 assert sum((c*H for c,H in zip(coeffs,polys)),fmpq_poly([]))==gg;assert Laurent(param_native(gg)).unit();print('FRESH_LCURVE_THREE_COVER_UNIT_GCD_PASS',k,gg.degree(),time.monotonic()-start,flush=True)
child=w['restricted_stage'];sub6=list(g);sub6[9]=(1-xi)*S;sub6[1]=g[10]-(3-xi)*sub6[9]-2*(2*xi-1)*S;sub6[3]=g[5];sub6[4]=g[10]-2*sub6[9]-(2*xi-1)*S;sub6[7]=g[10]+2*sub6[9]+3*xi*S;sub6[8]=(xi-3)*sub6[9]-(xi+2)*S;child_sources=[]
for rec in child['source_descriptors']:
 assert rec['source'][0]=='parent_quartic_after_six_Lcurve_planes';p=sources[rec['source'][1]].p.compose(*sub6)
 for F,k in [(xi,rec['xi_power_removed']),(xi-1,rec['xi_minus1_power_removed']),(xi-2,rec['xi_minus2_power_removed'])]:
  if k:q,remainder=divmod(p,F**k);assert not remainder;p=q
 child_sources.append(Laurent(p*fmpq(rec['rational_scale'])))
child_basis=[]
for i,n in enumerate(child['basis_DAG']):
 assert n['origin']=='source';row=child_sources[n['source']]
 for j,c in n['reductions']:assert 0<=j<i;row=row-scalar(c)*child_basis[j]
 scale=scalar(n['unit_normalization']);assert scale.unit();child_basis.append(row*scale)
assert len(child_sources)==840 and len(child_basis)==66
Pc=Laurent(discriminant(base['native']['SS']).compose(*sub6));extra_forms=[]
for rec in child['linear_relations']:
 L=decode(rec['linear_form']);j=rec['origin_variable'];mon=tuple(int(i==j)for i in range(12));assert not(L.coefficient(mon)-one)
 for h in range(12):
  if h not in [j,11]:assert not L.coefficient(tuple(int(i==h)for i in range(12)))
 row=Pc*L
 for b,c in rec['P_linear_trace']:assert 0<=b<66;row=row-scalar(c)*child_basis[b]
 assert not row;extra_forms.append(L)
assert {r['origin_variable']for r in child['linear_relations']}=={0,2,5,6,10};print('FRESH_LCURVE_FIVE_REMAINING_MODEL_COORDINATES_PASS',time.monotonic()-start,flush=True)
import sympy as s
X=base['xi'];e=s.Matrix([s.sympify(q,locals={'xi':X})for q in w['model_coordinates']]);assert e[11]==1
scaled=[]
for q in e:
 ex=s.Poly(s.cancel((X-1)*q),X,domain=s.QQ);scaled.append(ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in ex.terms()}))
sub=scaled+[xi,g[-1]]
assert all(not f.compose(*sub)for f in forms);assert all(not L.p.compose(*sub)for L in extra_forms)
for p in raw:assert not discriminant(p).compose(*sub)
Pscaled=discriminant(base['native']['SS']).compose(*sub);assert Laurent(Pscaled).unit();assert scaled[11]==xi-1
familylit=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers.json').read_text());family=json.loads((root/familylit['family_input']).read_text());xf,rf,y=s.symbols('x r y',real=True);xy=y**2+1/y;ry=1/y-y**2;V=base['T']*e;ell=cubic['literal']['original_coordinate_weights_ell']
for j in range(12):
 actual=s.cancel(y**(ell[j]-2)*V[j].subs(X,y**3+1));known=s.cancel(s.sympify(family['u'][j],locals={'x':xf,'r':rf}).subs({xf:xy,rf:ry}));assert s.cancel(actual-known)==0
Delta=s.factor((rf*(xf*xf-rf*rf)*((xf+3*rf)*(xf*xf-rf*rf)-8)*((xf+rf)*(xf-rf)**2-8)).subs({xf:xy,rf:ry}));assert s.cancel(Delta+256*(1-y**3)**3)==0;assert s.cancel((xy**2-ry**2)/4-y)==0
report={'status':'PASS_FRESH_ORIGINAL_LCURVE_NONZERO_X_CANDIDATE_COMPLETE','scope':'Original eta=xi-1, xi*(xi-1)*(xi-2)units, P,Sunitchart has exactlyoneprojectivemodel, matchedtoB(x=y²+y^-1,r=y^-1-y²), delta=-256(1-y³)^3. FullcurveASclassificationusespriorzerochart/axis/AS/modulitheorems, notrefreshedbythisscratchreport.','original_kernel_identities':792,'original_sources':964,'necessary_rows':621,'full_polynomial_cover_identities':18,'unit_parameter_covers':6,'restricted_sources':840,'restricted_rows':66,'additional_P_linear_model_coordinates':5,'model_original_Pfaffians_zero':495,'model_P_unit':True,'all12_original_family_coordinates_match':True,'model_coordinates':w['model_coordinates'],'native_P_at_scaled_point':str(Pscaled),'seconds':time.monotonic()-start};Path('work/3089_fresh_original_Lcurve_complete.json').write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
''';p=p.replace('FRESH_ORIGINAL_FIVE_P_LINEAR_RESIDUALS_PASS','FRESH_ORIGINAL_SIX_LCURVE_P_LINEAR_RESIDUALS_PASS').replace('FRESH_D0_NECESSARY_BASIS_ROW_PASS','FRESH_LCURVE_NECESSARY_ROW_PASS').replace('FRESH_ORIGINAL964_D0_NECESSARY_SOURCES_PASS','FRESH_ORIGINAL964_LCURVE_NECESSARY_SOURCES_PASS');Path('work/3089_fresh_original_Lcurve_complete.py').write_text(p)
