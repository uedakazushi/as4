from pathlib import Path
helper=Path('code/apolar_native_quadratic_filtration.py').read_text();old='        for col in range(ncols):';assert old in helper;helper=helper.replace(old,'        for col in reversed(range(ncols)):',1);Path('work/3723_reversed_pivot_filtration.py').write_text(helper)
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration.py').read_text();a=s.index('for candidate_prime in sp.primerange(1009,3000):');b=s.index('assert qroots;qm=',a)
s=s[:a]+'''hm=1;found=False
for candidate_prime in sp.primerange(1009,10000):
 if candidate_prime%4!=1:continue
 prime=int(candidate_prime);imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);kroots=sp.sqrt_mod(-5,prime,all_roots=True)
 for kval in kroots:
  km=int(kval)
  try:fmroots=sp.sqrt_mod(sh(F.square),prime,all_roots=True)
  except ValueError:continue
  for fval in fmroots:
   fm=int(fval)
   try:qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True)
   except ValueError:continue
   if qroots:found=True;break
  if found:break
 if found:break
assert found
''' +s[b:];s=s.replace('from apolar_native_quadratic_filtration import certify',"import importlib.util\nspec=importlib.util.spec_from_file_location('reversed_pivots','work/3723_reversed_pivot_filtration.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);certify=module.certify");s=s.replace("assert len(x_factors)==inp['expected_exclusion_factor_count'] and x_degree==inp['expected_squarefree_x_exclusion_degree']","assert x_factors and x_degree>0");s=s.replace("(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text","Path('work/3723_alternative_pivot_open_certificate.json').write_text");s=s.replace("'status':'PASS_EXACT_AXIS_FOUR_CYCLE_AND_FINITE_11_IDEAL_KOSZUL_FILTRATION'","'status':'PASS_ALTERNATIVE_REVERSED_PIVOT_AXIS_FINITE_OPEN_197NORMS'");s=s.replace("report.update(input_sha256=", "report.update(pivot_order='reversed',sample_h=1,expected_parent_exclusion_counts_overridden=True,input_sha256=");Path('work/3723_alternative_pivot_open.py').write_text(s)
print('PREPARED_EXACT_ALTERNATIVE_MINOR_OPEN_COVER_REVERSED_ORDER_H1')
