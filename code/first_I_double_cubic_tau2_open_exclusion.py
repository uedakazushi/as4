"""Fresh exact necessity, plane/line splitting and global extra-family growth."""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_generic_necessity import flint_flags

def verify_tau2_open_exclusion(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True);work=scratch/'work';work.mkdir()
 for name in ['code','research_inputs','research','certificates']:(scratch/name).symlink_to(root/name,target_is_directory=True)
 for item in inp['archive_sources']:
  raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
 st=time.monotonic();stages=[]
 def run(command,label):
  with (work/(label+'.log')).open('w')as log:
   process=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
   for line in process.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
   assert process.wait()==0,('FRESH_TAU2_OPEN_STAGE_FAILED',label)
  stages.append({'stage':label,'elapsed':time.monotonic()-st})
 def script(name,args=(),label=None):run([sys.executable,work/name,*args],label or name)
 def report(name):return json.load(open(work/(name+'.json')))
 native=work/'6099_curve_exact_integer_rows'
 run(['g++','-std=c++17','-O2','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flint_flags(root),'-lz','-o',native],'integer_backend_compile')
 def identities(paths,matrix,prefix,n,nt,nrows,expected_sha):
  assert hashlib.sha256((scratch/(matrix+'.bin')).read_bytes()).hexdigest()==expected_sha
  proposal=work/(prefix+'_proposal.txt')
  with proposal.open('w')as f:
   for a,path in enumerate(paths):
    obj=json.load(gzip.open(root/path,'rt'));N=obj['cleared_residual_source_numerators'];D=obj['common_denominator'];assert len(N)==n and obj['target_key']>=3000
    for num in N:f.write('('+num+')/('+D+');\n')
  run([native,matrix+'.bin',proposal,'work/'+prefix,'4'],prefix+'_all_rows')
  positive=report(prefix);assert positive['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
  assert (positive['source_functions_per_target'],positive['targets'],positive['all_rows_checked'])==(n,nt,nrows)
  return proposal,positive
 # Fixed sources are recomputed solely to bind selectors and coefficient controls.
 script('6215_double_root_generator_descent.py')
 descent=report('6215_double_root_generator_descent');assert descent['all96_symmetric_and96_alternating_entries_checked']==[96,96]
 script('6183_fixed_k_tau_congruence_source.py',['2','2','work/6183_k2_tau2_source'])
 script('6148_axis_constant_combined_module.py',['work/6183_k2_tau2_source.json','work/6183_k2_tau2_matrix'])
 parent=json.load(open(root/inp['fixed_parent_input']))
 fixedproposal,_=identities(parent['integer_witnesses'],'work/6183_k2_tau2_matrix','fixed_positive',1135,3,1360,parent['matrix_sha256'])
 script('6210_tau2_initial_nine_model.py',['work/6183_k2_tau2_source.json','work/6183_k2_tau2_matrix.json','work/fixed_positive','work/6210_tau2_k2_nine_model'])
 script('6211_tau2_fixed_small_linear_reduction.py',['work/6210_tau2_k2_nine_model.json','work/6211_tau2_k2_small'])
 script('6234_tau2_fixed_six_model.py')
 script('6189_fixed_tau_univariate_congruence_source.py',['2','work/6207_tau2_univariate_source'])
 original=report('6207_tau2_univariate_source');assert original['all228_original_term_divisibility_verified']==228 and len(original['original_all495_Pf8'])==495
 script('6208_tau2_univariate_combined_matrix.py')
 initial=inp['necessity_stages'][0]
 proposal,positive1=identities(initial['integer_witnesses'],'work/6208_tau2_univariate_matrix','6209_tau2_initial_integer_positive',1135,3,1360,initial['matrix_sha256'])
 script('6212_tau2_initial_actual_negative.py',['work/6208_tau2_univariate_matrix.bin',str(proposal),'work/6209_tau2_initial_integer_positive','work/6212_tau2_initial_actual_negative'])
 script('6217_tau2_initial_nine_univariate_kernel.py')
 script('6218_tau2_nine_univariate_pullback.py')
 script('6230_tau2_nine_membership_matrix.py')
 middle=inp['necessity_stages'][1]
 proposal,positive2=identities(middle['integer_witnesses'],'work/6230_tau2_nine_membership_matrix','6231_tau2_nine_integer_positive',474,3,495,middle['matrix_sha256'])
 script('6232_tau2_nine_actual_negative.py',['work/6230_tau2_nine_membership_matrix.bin',str(proposal),'work/6231_tau2_nine_integer_positive','work/6232_tau2_nine_actual_negative'])
 script('6233_tau2_six_univariate_pullback.py')
 script('6240_tau2_six_membership_matrix.py')
 last=inp['necessity_stages'][2]
 proposal,positive3=identities(last['integer_witnesses'],'work/6240_tau2_six_membership_matrix','6241_tau2_six_integer_positive',124,1,126,last['matrix_sha256'])
 script('6242_tau2_six_actual_negative.py',['work/6240_tau2_six_membership_matrix.bin',str(proposal),'work/6241_tau2_six_integer_positive','work/6242_tau2_six_actual_negative'])
 script('6243_tau2_five_univariate_pullback.py')
 script('6250_tau2_generic_plane_line_split.py')
 split=report('6250_tau2_generic_plane_line_split');assert split['original_Q_rank']==8 and len(split['six_cross_product_membership_identities'])==6 and split['all12_parent_plane_containment_identities']
 script('6251_tau2_global_extra_families.py')
 families=report('6251_tau2_global_extra_families');assert len(families['families'])==2 and families['primitive_binary_pairs_cover_all_quadric_fibres']
 assert all(r['all_original15Q_and_all495Pf_identically_zero']and r['top12_gaussian_polynomial_gcd_one_no_projective_base_points']for r in families['families'])
 for r in families['families']:
  assert r['original_selected_P_polynomial']==[['0']*7+['32'],['0']*7+[str(32*r['branch_sign'])]],'GLOBAL_FAMILY_P_MUST_BE_UNIT_32_ONE_PLUS_OR_MINUS_I_K7'
 script('6253_tau2_extra_generic_growth.py')
 growth=report('6253_tau2_extra_generic_growth');assert growth['status']=='PASS_BOTH_GLOBAL_TAU2_EXTRA_FAMILIES_BOTH_NAKS_ALL_CLOSED_PUNIT_NON_AS_BY_EXACT_GENERIC_GROWTH'
 assert len(growth['reports'])==4 and all(r['dimensions']=={'2':10,'3':20,'4':37}for r in growth['reports'])
 # The open base is specified without using irreducible factorization as an oracle.
 domain=[]
 for name,key in [('6217_tau2_initial_nine_univariate_kernel','native_denominator_union_radical'),('6218_tau2_nine_univariate_source','all_removed_content_union_radical'),('6233_tau2_six_univariate_source','new_D_K_and_content_union_radical'),('6243_tau2_five_univariate_source','new_D_K_and_content_union_radical'),('6250_tau2_generic_plane_line_split','new_split_unit_domain_radical')]:
  domain.append({'source':name,'field':key,'ascending_k_coefficients':report(name)[key]})
 from flint import fmpq,fmpq_poly
 assert all(fmpq_poly(list(map(fmpq,r['ascending_k_coefficients'])))for r in domain)
 negatives=[report(n+'_control')for n in ['6212_tau2_initial_actual_negative','6232_tau2_nine_actual_negative','6242_tau2_six_actual_negative']]
 assert all(r['status']=='PASS_ACTUAL_UNIVARIATE_TAU2_UNSELECTED_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_PRECHECK_INTEGER_LITERAL'for r in negatives)
 for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
 return {'status':'PASS_TAU2_EXPLICIT_OPEN_ORIGINAL_CHART_ALL_NON_AS_AND_TWO_GLOBAL_EXTRA_FAMILIES_ALL_CLOSED_PUNIT_NON_AS','scope':inp['scope'],'fresh_original228term_Q15_all495Pf':True,'three_necessity_stages':[{k:r[k]for k in ['status','source_functions_per_target','targets','all_rows_checked','seconds']}for r in [positive1,positive2,positive3]],'three_actual_unselected_same_proposal_negatives':negatives,'full_kernel_dimensions':[9,6,5],'open_base_H_is_product_of_these_nonzero_polynomials':domain,'plane_or_extra_line_original_Q_identities':split,'two_global_polynomial_extra_families':families,'both_families_both_Naks_generic_growth':growth,'both_global_families_P_equals_32_one_plus_or_minus_i_k7_unit_for_ALL_k_unit':True,'all_closed_extra_fibre_H4_ge37_by_polynomial_rank_specialization':True,'all_closed_tau2_original_candidate_exhaustion_asserted':False,'other_chart_coverage_asserted':False,'full_AS4_complete':False,'independent_audit':'pending','novelty':'unsearched','CAS_or_FireFly_invoked':False,'stages':stages,'seconds':time.monotonic()-st}
