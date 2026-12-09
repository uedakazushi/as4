"""Remove cube roots from double-root relation growth, plus a six-point fibre."""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_generic_necessity import flint_flags

def verify_generator_descent_and_tau2_k2(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True);work=scratch/'work';work.mkdir()
 for name in ['code','research_inputs','research','certificates']:(scratch/name).symlink_to(root/name,target_is_directory=True)
 for item in inp['archive_sources']:
  raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
 st=time.monotonic();stages=[]
 def run(command,label):
  with (work/(label+'.log')).open('w')as log:
   process=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
   for line in process.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
   assert process.wait()==0,('FRESH_GENERATOR_DESCENT_STAGE_FAILED',label)
  stages.append({'stage':label,'elapsed':time.monotonic()-st})
 def script(name,args=(),label=None):run([sys.executable,work/name,*args],label or name)
 script('6215_double_root_generator_descent.py')
 descent=json.load(open(work/'6215_double_root_generator_descent.json'))
 assert descent['status']=='PASS_EXACT_ALL_DOUBLE_ROOT_COEFFICIENTS_GENERATOR_DESCENT_REMOVES_CUBE_ROOT_FROM_GROWTH_MODEL'
 assert descent['all96_symmetric_and96_alternating_entries_checked']==[96,96]
 assert descent['selected_original_six_symmetric_P_scale']=='k^-5'and descent['generator_change_polynomial_identity_covers_all_T_including_zero']
 native=work/'6099_curve_exact_integer_rows'
 run(['g++','-std=c++17','-O2','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flint_flags(root),'-lz','-o',native],'integer_backend_compile')
 source='work/6183_k2_tau2_source';matrix='work/6183_k2_tau2_matrix'
 script('6183_fixed_k_tau_congruence_source.py',['2','2',source],'fresh_original_fixed_source')
 raw=json.load(open(scratch/(source+'.json')));assert raw['all_original_N_terms_divisibility_verified']==228 and len(raw['original_all495_Pf8'])==495
 script('6148_axis_constant_combined_module.py',[source+'.json',matrix],'fixed_matrix')
 meta=json.load(open(scratch/(matrix+'.json')));assert meta['binary_sha256']==inp['matrix_sha256']
 assert (meta['source_rank'],meta['combined_rank'],meta['all_rows'])==(1126,1135,1360)
 assert meta['free_Pw_indices']==list(range(9))and meta['dependent_Pw_indices']==[9,10,11]
 proposal=work/'fixed_proposals.txt'
 with proposal.open('w')as f:
  for a,path in enumerate(inp['integer_witnesses']):
   obj=json.load(gzip.open(root/path,'rt'));assert obj['target_key']==3009+a;N=obj['cleared_residual_source_numerators'];D=obj['common_denominator'];assert len(N)==1135 and int(D)>0
   for n in N:f.write('('+n+')/('+D+');\n')
 positive='work/fixed_positive'
 run([native,matrix+'.bin',proposal,positive,'4'],'three_original_all1360_integer_identities')
 exact=json.load(open(scratch/(positive+'.json')));assert exact['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
 assert (exact['source_functions_per_target'],exact['targets'],exact['all_rows_checked'])==(1135,3,1360)
 script('6156_axis_actual_unselected_row_negative.py',[matrix+'.bin',str(proposal),positive,'work/fixed_negative'],'actual_unselected_negative')
 negative=json.load(open(work/'fixed_negative_control.json'));assert negative['status']=='PASS_ACTUAL_AXIS_UNSELECTED_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_INTEGER_LITERAL'
 nine='work/6210_tau2_k2_nine_model'
 script('6210_tau2_initial_nine_model.py',[source+'.json',matrix+'.json',positive,nine],'three_linears_full_nine_kernel')
 initial=json.load(open(scratch/(nine+'.json')));assert initial['status']=='PASS_NATIVE_ORIGINAL_TAU2_THREE_LINEAR_NECESSITIES_AND_FULL_NINE_KERNEL'
 assert len(initial['necessary_linear_forms'])==3 and len(initial['free_original_coordinate_indices'])==9
 script('6211_tau2_fixed_small_linear_reduction.py',[nine+'.json','work/6211_tau2_k2_small'],'three_more_plus_one_linears')
 small=json.load(open(work/'6211_tau2_k2_small.json'));assert small['final_coordinate_count']==5 and len(small['iterations'])==2
 for item,dim,ns,nb,nrhs,nrows in zip(small['iterations'],[9,6],[468,119],[474,124],[3,1],[495,126]):
  assert (item['variables_before'],item['selected_actual_source_count'],item['combined_basis_size'],len(item['identities']))==(dim,ns,nb,nrhs)
  assert all(v['all_degree4_rows_verified']==nrows for v in item['identities'])
 assert small['P']!='0'
 script('6213_tau2_fixed_six_candidate_RUR.py')
 finite=json.load(open(work/'6213_tau2_k2_six_candidate_RUR.json'))
 assert finite['status']=='PASS_FIXED_K2_TAU2_ALL_ORIGINAL_CANDIDATES_EXACTLY_SIX_PROJECTIVE_POINTS'
 assert finite['selected_original_Pf_indices']==[0,1,2,5,6]
 assert (finite['plane_degree'],finite['outside_degree'])==(4,2)
 assert finite['squarefree']and finite['all_original_Q15_and495Pf_zero_and_P_coprime']
 assert len(finite['affine_standard_monomials'])==6 and len(finite['infinity_finite_standard_monomials'])==9
 script('6216_tau2_k2_extra_two_growth.py')
 growth=json.load(open(work/'6216_tau2_k2_extra_two_growth.json'))
 assert growth['status']=='PASS_FIXED_K2_TAU2_ALL_SIX_ORIGINAL_CANDIDATES_NON_AS_BOTH_NAKS_AND_ALL_R_ROOTS'
 assert growth['new_generator_descent_avoids_cube_root_extension']and len(growth['extra_two_points_both_Naks'])==4
 assert all(r['dimensions']=={'3':20,'4':37}and r['all_original15Q_and495Pf_zero_and_Pnonzero']and r['normalized_original_C_rank']==6 for r in growth['extra_two_points_both_Naks'])
 for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
 return {'status':'PASS_GLOBAL_DOUBLE_ROOT_RATIONAL_GENERATOR_DESCENT_AND_FIXED_K2_TAU2_EXACT_SIX_NON_AS_POINTS','scope':inp['scope'],'global_generator_descent':descent,'fresh_original228term_source_and_ALL495Pf':True,'three_initial_all1360_integer_identities':exact,'actual_unselected_same_proposal_negative':negative,'free_Pw_moved_left_not_assumed_zero':True,'native_additional_three_all495_and_one_all126_row_identities':True,'full_five_kernel':True,'six_original_projective_points_exact':True,'four_plane_points_NONAS_by_parent768':True,'two_other_points_both_Naks_A3_A4':[r['dimensions']for r in growth['extra_two_points_both_Naks']],'all_r_roots_and_both_T_roots_covered':True,'CAS_or_FireFly_invoked':False,'entire_tau2_curve_classified':False,'other_chart_coverage_asserted':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'stages':stages,'seconds':time.monotonic()-st}
