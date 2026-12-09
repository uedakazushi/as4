from pathlib import Path
p=Path('work/3068_raw_Lcurve_unit_module.py').read_text();exec(compile(p[:p.index('pending=[')],'Lcurve_tools','exec'))
X=s.symbols('xi',real=True);zz=s.symbols('v0:12');relations=json.loads(Path('work/3081_Lcurve_six_plane_residual_kernel.json').read_text())['relations'];e=[None]*12;e[11]=s.Integer(1);e[9]=1-X
for rec in relations:
 j=rec['origin_variable'];q=rec['linear_form'];ex=s.sympify(q['polynomial'],locals={**{'v'+str(i):zz[i]for i in range(12)},'xi':X})*X**q['xi_shift']*(X-1)**q['localized_parameter_shifts'][0]*(X-2)**q['localized_parameter_shifts'][1];assert s.cancel(s.diff(ex,zz[j]))==1;assert all(s.cancel(s.diff(ex,zz[k]))==0 for k in range(12)if k not in [j,11]);e[j]=-s.cancel(ex.subs({zz[k]:int(k==11)for k in range(12)}))
e[1]=s.cancel(e[10]-(3-X)*e[9]-2*(2*X-1));e[3]=e[5];e[4]=s.cancel(e[10]-2*e[9]-(2*X-1));e[7]=s.cancel(e[10]+2*e[9]+3*X);e[8]=s.cancel((X-3)*e[9]-(X+2));assert all(q is not None for q in e)
def np(ex):return ctx.from_dict({(0,)*12+(int(m[0]),0):fmpq(str(c))for m,c in s.Poly(s.cancel(ex),X,domain=s.QQ).terms()})
scaled=[np((X-1)*q)for q in e];sub=scaled+[g[-2],g[-1]]
for ix,q in nn['sources']:assert not transform_polynomial(q).compose(*sub)
Ps=transform_polynomial(nn['SS']).compose(*sub);assert Laurent(Ps).unit();print('LCURVE_MODEL_ALL_ORIGINAL495_PF_AND_UNIT_P_PASS',str(Ps),time.monotonic()-start,flush=True)
original=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json').read_text());T=s.Matrix([[s.sympify(c,locals={'xi':X})for c in row]for row in original['compact_change']]);ell=original['original_coordinate_weights_ell'];familylit=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_eta1_three_exceptional_fibers.json').read_text());family=json.loads(Path(familylit['family_input']).read_text());x,r,y=s.symbols('x r y',real=True);xy=y**2+1/y;ry=1/y-y**2;V=T*s.Matrix(e)
for j in range(12):
 actual=s.cancel(y**(ell[j]-2)*V[j].subs(X,y**3+1));known=s.cancel(s.sympify(family['u'][j],locals={'x':x,'r':r}).subs({x:xy,r:ry}));assert s.cancel(actual-known)==0
Delta=s.factor((r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8)).subs({x:xy,r:ry}));assert s.cancel(Delta+256*(1-y**3)**3)==0;assert s.cancel((xy**2-ry**2)/4-y)==0
report={'status':'PASS_EXACT_LCURVE_MODEL_ORIGINAL_FAMILY_MATCHING','canonical_coordinates':[str(q)for q in e],'native_P_at_scaled_point':str(Ps),'scaled_S':'xi-1','family_input':familylit['family_input'],'original_x':'y²+y^-1','original_r':'y^-1-y²','family_delta':str(Delta),'full_original_Pfaffians_zero':495,'all12_original_family_coordinates_match':True,'candidate_parameter_units':['xi','xi-1','xi-2'],'canonical_B_invariants':{'alpha':'(y³+1)/(1-y³)','beta':'(1-y³)^3/y³'},'seconds':time.monotonic()-start};Path('work/3087_Lcurve_model_matching.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
