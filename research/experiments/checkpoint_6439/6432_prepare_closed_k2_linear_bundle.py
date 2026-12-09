from pathlib import Path
import gzip,json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity';dest=Path('research/experiments/checkpoint_6432');dest.mkdir(exist_ok=True)
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
items=[]
names=['6300_two_parameter_double_root_original_source.py','6300_two_parameter_double_root_original_source.json','6307_export_two_parameter_all_source_raw.py','6319_construct_three_L_residual_targets.py','6398_build_original_k2_before_generic_prefix.py','6398_original_k2_all_sources_input.json','6403_rename_fixed_k2_tau_as_coefficient_parameter.py','6345_k2_known_curve_unit_prefix.cpp','6414_parallel_dense_rational_tau_field_prefix.cpp','6428_fresh_original_source_and_L_binding.py','6409_compare_old_k2_domain_with_recorded_tau_poles.py','6426_check_small_frame_closed_tau_cover.py','6427_mutate_actual_unselected_target_row.py']
for name in names:
 p=Path('work')/name;target=dest/name;compressed=p.stat().st_size>100000
 if compressed:
  target=Path(str(target)+'.gz')
  with gzip.GzipFile(str(target),'wb',mtime=0)as f:f.write(p.read_bytes())
 else:shutil.copy2(p,target)
 items.append({'archive':str(target),'gzip':compressed,'scratch_name':name,'uncompressed_sha256':sha(p)})
descriptors=[('6399_original_k2_early_known_curve_prefix','6345_k2_known_curve_unit_prefix',854,False),('6400_original_k2_early_known_curve_prefix_stage2','6345_k2_known_curve_unit_prefix',93,False),('6406_original_k2_rational_tau_field','6414_parallel_dense_rational_tau_field_prefix',55,True),('6408_original_k2_rational_tau_field_stage2','6414_parallel_dense_rational_tau_field_prefix',7,False),('6418_original_k2_parallel_field_stage3','6414_parallel_dense_rational_tau_field_prefix',23,False),('6420_original_k2_parallel_field_stage4','6414_parallel_dense_rational_tau_field_prefix',12,False)]
stages=[]
for prefix,native,n,rename in descriptors:
 for suffix in ['_report.json','_pivots.txt']:
  p=Path('work')/(prefix+suffix);target=dest/p.name;shutil.copy2(p,target);items.append({'archive':str(target),'gzip':False,'scratch_name':('expected_'if suffix=='_report.json'else'')+p.name,'uncompressed_sha256':sha(p)})
 stages.append({'prefix':prefix,'native':native,'pivots_count':n,'rename_before':rename,'pivots':prefix+'_pivots.txt','expected_report':'expected_'+prefix+'_report.json','residual_sha256':sha('work/'+prefix+'_residual.bin')})
literals=[]
for i in range(3):
 p=Path('work')/('6425_small_frame_exact_all_rows.target'+str(i)+'.literal.json.gz');target=dest/p.name;shutil.copy2(p,target);literals.append(str(target))
p=Path('work/6421_small_univariate_frame.json');target=dest/p.name;shutil.copy2(p,target)
oldslug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity';current='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_tau2_all_closed_AS_exclusion';oldinput='research_inputs/'+oldslug+'.json'
pins=dict(json.load(open('research_inputs/'+current+'.json'))['pinned_sha256']);pins.update(json.load(open(oldinput))['pinned_sha256'])
parents={}
for suffix in ['generic_three_linear_necessity','tau2_all_closed_AS_exclusion','tau4_all_closed_AS_exclusion','kplusone_curve_all_closed_exclusion']:
 p='certificates/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'+suffix+'_certificate.json';parents[p]=json.load(open(p))['status'];pins[p]=sha(p)
for p in [oldinput,'research_inputs/'+current+'.json','code/first_I_double_cubic_ktwo_closed_linears.py','code/verify_'+slug+'.py',*literals,str(target),'research/experiments/checkpoint_6324/6319_three_L_residual_targets_summary.json']+[a['archive']for a in items]:pins[p]=sha(p)
inp={'schema_version':1,'scope':'Original global N/P-unit rank-six chart on kappa=r^3=2, all closed tau=T^2 nonzero. Outside tau=2,4,9/2 the original three construction L rows vanish scheme-theoretically. At those three coefficients AS exclusion follows from proved parents, so every possible AS object on this curve satisfies the original L rows. No necessity for all rank-six points at those three coefficients, no additional A0, no kappa2 AS exclusion and no other-chart/full-AS4 classification asserted.','parents':parents,'pinned_sha256':pins,'archive_sources':items,'prefix_stages':stages,'renamed_input_sha256':sha('work/6405_original_k2_rational_tau_input.bin'),'frame_selection':str(target),'frame_sha256':sha('work/6421_small_univariate_frame.bin'),'integer_literals':literals,'old_generic_input':oldinput,'limitations':['Independent audit pending; novelty unsearched.','Old integer identities use the pinned completed all-row characteristic-zero verification, with source and monomial prefix rebuilt freshly; no new generic-to-closed inference without denominator check.','Full AS4 and additional A0 necessity remain open.']}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_WIP_NATIVE_VERIFIER_INPUT',len(pins),flush=True)
