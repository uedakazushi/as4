from pathlib import Path
import json,gzip,hashlib,shutil,subprocess,sys,tempfile,time
root=Path.cwd();scratch=Path(tempfile.mkdtemp(prefix='as4-k2-four-A-'));work=scratch/'work';work.mkdir();st=time.monotonic();sys.path.insert(0,str(root/'code'));from first_I_double_cubic_generic_necessity import flint_flags
print('FRESH_CONDITIONAL_A_SOURCE_SCRATCH',scratch,flush=True)
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
expected_file=root/'work/6463_closed_A_expected_artifacts.json';EXPECTED=json.load(open(expected_file))if expected_file.exists()else None
def expected_sha(name):
 if EXPECTED is None:return sha(root/'work'/name)
 assert name in EXPECTED,'MISSING_PINNED_EXPECTED_ARTIFACT';return EXPECTED[name]
for name in ['code','research_inputs','research','certificates']:(scratch/name).symlink_to(root/name,target_is_directory=True)
inputs=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json']
for path in inputs:
 inp=json.load(open(root/path))
 for item in inp['archive_sources']:
  data=(root/item['archive']).read_bytes();data=gzip.decompress(data)if item['gzip']else data;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
forms=json.load(open(root/inputs[1]))['additional_linear_forms'];assert forms==json.load(open(root/'work/6348_conditional_additional_L_input.json'))['forms'];(work/'5900_conditional_parameter_module.json').write_text(json.dumps({'targets':forms})+'\n')
names=['6348_prepare_conditional_additional_L_module.py','6431_specialize_conditional_A0_at_original_k2.py','6445_add_all_original_pfaffians_to_conditional_k2.py','6456_fixed_k2_tau3_all_pf_nine_target_source.py','6457_fixed_tau3_small_QQ_kernel_lifts.py','6459_fixed_tau3_direct_three_A_certificates.py','6462_fixed_actual_frame_and_negative.py','6453_conditional_k2_three_frame_closed_domain_gcd.py','6431_conditional_k2_known_unit_prefix_pivots.txt','6433_conditional_k2_small_frame.json','6440_conditional_k2_alternative_frame.json','6447_conditional_k2_all_pf_frame.json']
for name in names:shutil.copy2(root/'work'/name,work/name)
stages=[]
def run(command,label,expected=0):
 print('BEGIN_FRESH_CONDITIONAL_A_STAGE',label,'seconds',time.monotonic()-st,flush=True)
 with (work/(label+'.log')).open('w')as f:proc=subprocess.run(list(map(str,command)),cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
 assert proc.returncode==expected,('FRESH_CONDITIONAL_A_FAILED',label,proc.returncode,str(scratch));stages.append({'stage':label,'seconds':time.monotonic()-st});print('PASS_FRESH_CONDITIONAL_A_STAGE',label,'seconds',time.monotonic()-st,flush=True)
def script(name,label=None,args=()):run([sys.executable,work/name,*args],label or name)
script('6428_fresh_original_source_and_L_binding.py','fresh_original_all228_Q15_Pf495_and_L3')
script('5894_double_surface_global_33Pf_export.py','fresh_original_full_nine_kernel_and_708sources')
assert sha(work/'5894_double_surface_conditional_708_plus9.bin')=='3881e13c619cae4186dcb86d8aab082e1983289668050da83959e22348325232'
script('6348_prepare_conditional_additional_L_module.py','fixed_explicit_A_forms_actual_PA_targets_not_pilot_execution')
assert sha(work/'6348_conditional_additional_L_module.bin')=='a9ef084366d59ccbc8329113a89ec60db95e8efc87a596a0550f6e24beb369de'
script('6431_specialize_conditional_A0_at_original_k2.py','exact_early_kappa2_conditional_specialization')
assert sha(work/'6431_conditional_original_k2_three_A.bin')==expected_sha('6431_conditional_original_k2_three_A.bin')
script('6445_add_all_original_pfaffians_to_conditional_k2.py','fresh_all495_original_pf_full_closed_nine_kernel')
assert sha(work/'6445_conditional_k2_all_original_pf_sources.bin')=='a596392629cca0efffff57a26d84cef52ce5da510381d66d746bf1252cea5ff9'
native=work/'6345_k2_known_curve_unit_prefix';integer=work/'6099_curve_exact_integer_rows';flags=flint_flags(root)
run(['g++','-O2','-std=c++17',work/'6345_k2_known_curve_unit_prefix.cpp',*flags,'-o',native],'compile_exact_known_S_unit_prefix')
run(['g++','-O2','-std=c++17','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flags,'-lz','-o',integer],'compile_pinned_exact_integer_all_rows')
for source,prefix,renamed in [('6431_conditional_original_k2_three_A.bin','6431_conditional_k2_known_unit_prefix','6433_conditional_k2_rational_tau_input'),('6445_conditional_k2_all_original_pf_sources.bin','6446_conditional_k2_full_pf_prescribed_prefix','6447_conditional_k2_all_pf_rational_tau_input')]:
 run([native,work/source,'work/'+prefix,'1200',work/'6431_conditional_k2_known_unit_prefix_pivots.txt'],prefix+'_all312_exact_pivots')
 a=json.load(open(work/(prefix+'_report.json')));b=json.load(open(root/'work'/(prefix+'_report.json')));assert a['unit_pivots']==312 and a['stop']=='PRESCRIBED_PREFIX_COMPLETE'and a['target_unit_scales']==b['target_unit_scales']
 assert sha(work/(prefix+'_residual.bin'))==expected_sha(prefix+'_residual.bin')
 script('6403_rename_fixed_k2_tau_as_coefficient_parameter.py',renamed+'_rename',args=[str(work/(prefix+'_residual.bin')),'work/'+renamed]);assert sha(work/(renamed+'.bin'))==expected_sha(renamed+'.bin')
specs=[('6433_conditional_k2_small_frame','6433_conditional_k2_rational_tau_input.bin','6438_conditional_k2_exact_all_rows'),('6440_conditional_k2_alternative_frame','6433_conditional_k2_rational_tau_input.bin','6443_conditional_k2_alternative_exact_all_rows'),('6447_conditional_k2_all_pf_frame','6447_conditional_k2_all_pf_rational_tau_input.bin','6449_conditional_k2_all_pf_exact_all_rows')]
positives=[];negatives=[]
def integer_and_negative(matrix,proposal,prefix):
 run([integer,matrix,proposal,'work/'+prefix,'4'],prefix+'_all183_integer_rows')
 r=json.load(open(work/(prefix+'.json')));assert r['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(r['source_functions_per_target'],r['targets'],r['all_rows_checked'])==(154,3,183);positives.append(r)
 neg=prefix+'_negative';script('6462_fixed_actual_frame_and_negative.py',neg+'_actual_mutation',args=['negative',str(matrix),'work/'+neg]);m=json.load(open(work/(neg+'.json')));assert m['all_source_bytes_unchanged']
 run([integer,'work/'+neg+'.bin',proposal,'work/'+neg+'_integer','4'],neg+'_allrows_reject',expected=1);assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(m['row'])in(work/(neg+'_allrows_reject.log')).read_text();negatives.append(m)
for frame,source,positive in specs:
 script('6462_fixed_actual_frame_and_negative.py',frame+'_fixed_actual_frame_export',args=['frame',str(work/source),str(work/(frame+'.json')),'work/'+frame]);assert sha(work/(frame+'.bin'))==expected_sha(frame+'.bin')
 proposal=work/(positive+'_proposal.txt')
 with proposal.open('w')as f:
  for i in range(3):
   d=json.load(gzip.open(root/'work'/(positive+'.target'+str(i)+'.literal.json.gz'),'rt'));assert d['target_key']==6003+i and len(d['cleared_residual_source_numerators'])==154
   for num in d['cleared_residual_source_numerators']:f.write('('+num+')/('+d['common_denominator']+');\n')
 integer_and_negative(work/(frame+'.bin'),proposal,positive)
script('6456_fixed_k2_tau3_all_pf_nine_target_source.py','fixed_tau3_all1203sources_and_nine_actual_Pw')
assert sha(work/'6456_fixed_k2_tau3_all_pf_nine_Pw_source.bin')=='45904db7637af544b2333602dfab878b6644ac3d7e6f6018d438927103be25e2'
run([native,work/'6456_fixed_k2_tau3_all_pf_nine_Pw_source.bin','work/6456_fixed_k2_tau3_prescribed_prefix','1200',work/'6431_conditional_k2_known_unit_prefix_pivots.txt'],'fixed_tau3_all312_constant_pivots')
assert sha(work/'6456_fixed_k2_tau3_prescribed_prefix_residual.bin')=='98f809d2fae393df9304a924680bb4add80ae0ae30e8b353cf5d5c1ecb2891ef'
script('6457_fixed_tau3_small_QQ_kernel_lifts.py','fixed_tau3_small_QQ_kernel_all183_rows')
script('6459_fixed_tau3_direct_three_A_certificates.py','fixed_tau3_all_free_Pw_columns_cancel_exactly')
assert sha(work/'6459_fixed_tau3_direct_A_actual_frame.bin')==expected_sha('6459_fixed_tau3_direct_A_actual_frame.bin')
integer_and_negative(work/'6459_fixed_tau3_direct_A_actual_frame.bin',work/'6459_fixed_tau3_direct_A_actual_frame_proposal.txt','6460_fixed_tau3_direct_A_integer_rows')
script('6453_conditional_k2_three_frame_closed_domain_gcd.py','fresh_three_actual_integer_denominators_closed_gcd')
cover=json.load(open(work/'6453_conditional_k2_three_frame_closed_domain_gcd.json'));assert cover['common_outside_known_S_degree']==1 and cover['common_outside_known_S_factors']==[{'coefficients':['-3','1'],'degree':1,'multiplicity':1}]
r={'status':'PASS_FRESH_ORIGINAL_KAPPA2_CONDITIONAL_NINE_SOURCE_ALL_CLOSED_ADDITIONAL_A3_NECESSITY_OUTSIDE_KNOWN_S_WITH_FIXED_TAU3_AND_FOUR_REAL_NEGATIVES','scratch':str(scratch),'all_four_positive_integer_reports':positives,'all_four_actual_unselected_word_negatives':negatives,'all_original_L3_pivot_determinant_at_k2':'256','all_original708_sources_and495_extra_Pf_freshly_rebuilt':True,'explicit_A_forms_only_not_pilot_reconstruction':True,'all_source_prefixes312_known_S_units_exactly_replayed':True,'three_polynomial_frames_cover_except_tau3_verified_by_exact_univariate_gcd':cover,'fixed_tau3_direct_three_PA_memberships_no_free_Pw_as_source':True,'full_AS4_complete':False,'kappa2_AS_exclusion_geometry_proved':False,'stages':stages,'seconds':time.monotonic()-st};(root/'work/6461_fresh_conditional_A_source_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
