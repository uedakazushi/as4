from pathlib import Path
p=Path('code/first_I_resonant_moduli_quotient.py')
a=Path('work/4906_resonant_reflection_class_cover.py').read_text();prefix=a[:a.index('st=time.monotonic();')];prefix=prefix.replace("sys.path.insert(0,str(Path('code').resolve()))\n",'');body=a[a.index('st=time.monotonic();'):a.index("report={'status':")].replace('root=Path.cwd()','root=Path(root)')
b=Path('work/4908_class_cover_split_and_cyclic_weights.py').read_text();extra=b[b.index('pairs=list('):b.index("print('PASS_ALL_ACTUAL")]
g=Path('work/4903_third_resolvent_curve_geometry.py').read_text();geo=g[g.index('st=time.monotonic();'):g.index("Path('work/4903")].replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())");geo+='return report\n'
last='''geometry=verify_resolvent_geometry(root)
u0,a0,b0=S.symbols('u0 a0 b0');q=u0*(u0*u0+a0*u0+b0);XX=u0+a0+b0/u0;YY=1-b0/u0**2
assert S.cancel(q*YY**2-XX*(XX*XX-2*a0*XX+a0*a0-4*b0))==0
assert S.cancel(b0/u0+a0+b0/(b0/u0)-XX)==0
assert S.cancel(-b0/u0**2*(1-b0/(b0/u0)**2)-YY)==0
assert 256*S.Rational((100-3*17)**3,17**2*(100-4*17))==S.Rational(941192,289)
assert records[2]['hyperelliptic_Z_reflection_sign']==-1
report={'status':'PASS_RESONANT_GENERIC_CLASS_COVER_TWO_RATIONAL_AND_ONE_ELLIPTIC_QUOTIENT_COMPONENTS','actual_original_reflection':records,'first_two_split_invariant_covers':splits,'all_original_global_kernel_mu6_weights_and_all_normalized_V_mu3_weights_verified':True,'third_cover_geometry':geometry,'two_rational_quotient_components':'k(u),u=h^3; reflection swaps the two marked branches of each type','elliptic_quotient':{'source':'Y^2=u*(u^2+c*u+b)','actual_J':'(u,Y)->(b/u,-b*Y/u^2)','map_X':'u+c+b/u','map_Y':'Y*(1-b/u^2)','target':'Y^2=X*(X^2-2*c*X+c^2-4*b)','standard_curve':'Y^2=X^3-10*X^2+17*X','j_invariant':'941192/289'},'total_quotient_components':3,'rational_components':2,'elliptic_components':1,'degree_over_projection_quotient_of_each_component':2,'full_cross_coefficient_generic_orbits_use_complete_normalizer_parent':True,'all_closed_curve_classification_proved':False,'uniform_open_set_of_closed_AS_coefficients_proved':False,'seconds':time.monotonic()-st}
return report
'''
p.write_text('"""Exact generic class-cover quotient, including actual reflection sign."""\n'+prefix+'\ndef verify_resolvent_geometry(root):\n'+''.join(' '+line+'\n'for line in geo.splitlines())+'\ndef verify_moduli_quotient(root):\n'+''.join(' '+line+'\n'for line in (body+extra+last).splitlines()))
print(p)
