"""Closed tau=4 exclusion by two polynomial frames and independent axes."""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_generic_necessity import flint_flags

def verify_tau4_all_closed(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True);work=scratch/'work';work.mkdir()
 for name in ['code','research_inputs','research','certificates']:(scratch/name).symlink_to(root/name,target_is_directory=True)
 for item in inp['archive_sources']:
  raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw
  assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
 st=time.monotonic();stages=[]
 def run(command,label):
  with (work/(label+'.log')).open('w')as log:
   process=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
   for line in process.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
   assert process.wait()==0,('FRESH_TAU4_STAGE_FAILED',label)
  stages.append({'stage':label,'elapsed':time.monotonic()-st})
 def script(name,args=(),label=None):run([sys.executable,work/name,*args],label or name)
 def proposals(paths,name):
  dest=work/name
  with dest.open('w')as f:
   for path in paths:
    obj=json.load(gzip.open(root/path,'rt'));D=obj['common_denominator'];N=obj['cleared_residual_source_numerators'];assert len(N)==1082 and D!='0'
    for n in N:f.write('('+n+')/('+D+');\n')
  return dest
 native=work/'6099_curve_exact_integer_rows'
 run(['g++','-std=c++17','-O2','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flint_flags(root),'-lz','-o',native],'integer_backend_compile')
 script('6183_fixed_k_tau_congruence_source.py',['2','4','work/6185_k2_tau4_source'],'fresh_fixed_k2_control_source')
 script('6189_fixed_tau_univariate_congruence_source.py')
 source=json.load(open(work/'6189_tau4_univariate_source.json'))
 assert source['status']=='PASS_EXACT_FIXED_TAU_ORIGINAL_UNIT_CONGRUENCE_AND_UNIVARIATE_ALL495_SOURCE_ONLY'
 assert source['all228_original_term_divisibility_verified']==228 and len(source['original_all495_Pf8'])==495
 assert source['all_Q_P_Pf_k2_exact_proportional_to_independent_fixed_source']
 script('6190_tau4_univariate_combined_matrix.py')
 script('6199_rebuild_tau4_common_frame_exact.py')
 results=[]
 for frame in inp['frames']:
  matrix=frame['matrix'];meta=json.load(open(scratch/frame['metadata']))
  assert hashlib.sha256((scratch/matrix).read_bytes()).hexdigest()==frame['matrix_sha256']==meta['binary_sha256']
  assert meta['combined_basis_size']==1082 and meta['all_rows']==1360 and len(meta['free_Pw_indices'])==4
  prop=proposals(frame['integer_witnesses'],frame['proposal_name']);positive=frame['positive']
  run([native,matrix,prop,positive,'4'],frame['label']+'_all1360_positive')
  exact=json.load(open(scratch/(positive+'.json')))
  assert exact['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
  assert (exact['source_functions_per_target'],exact['targets'],exact['all_rows_checked'])==(1082,8,1360)
  assert [r['target_key']for r in exact['records']]==[3000+j for j in meta['dependent_Pw_indices']]
  script('6193_tau4_univariate_actual_negative.py',[matrix,str(prop),positive,frame['negative']],frame['label']+'_actual_negative')
  neg=json.load(open(scratch/(frame['negative']+'_control.json')))
  assert neg['status']=='PASS_ACTUAL_UNIVARIATE_TAU4_UNSELECTED_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_PRECHECK_INTEGER_LITERAL'
  script('6194_tau4_univariate_eight_kernel_Pzero.py',[frame['metadata'],positive,frame['empty']],frame['label']+'_full_kernel_and_Pzero')
  empty=json.load(open(scratch/(frame['empty']+'.json')))
  assert empty['original_P_pullback_identically_zero']and len(empty['necessary_linear_coefficients'])==8
  results.append({'label':frame['label'],'all1360_integer_rows':exact,'same_proposal_actual_negative':neg,'all_eight_linears_full_four_kernel_Pzero':True,'free_Pw_indices':meta['free_Pw_indices'],'denominator_radical':empty['excluded_denominator_radical']})
 axes=[]
 for axis in inp['axes']:
  prefix=axis['prefix'];script('6183_fixed_k_tau_congruence_source.py',[axis['k'],'4',prefix+'_source'],axis['label']+'_fresh_original_source')
  raw=json.load(open(scratch/(prefix+'_source.json')));assert raw['all_original_N_terms_divisibility_verified']==228 and len(raw['original_all495_Pf8'])==495
  script('6148_axis_constant_combined_module.py',[prefix+'_source.json',prefix+'_matrix'],axis['label']+'_matrix')
  meta=json.load(open(scratch/(prefix+'_matrix.json')));assert meta['binary_sha256']==axis['matrix_sha256']
  assert (meta['source_rank'],meta['combined_rank'],meta['all_rows'])==(1078,1082,1360)
  prop=proposals(axis['integer_witnesses'],axis['label']+'_proposal.txt');positive=prefix+'_positive'
  run([native,prefix+'_matrix.bin',prop,positive,'4'],axis['label']+'_all1360_positive')
  exact=json.load(open(scratch/(positive+'.json')));assert exact['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
  assert (exact['source_functions_per_target'],exact['targets'],exact['all_rows_checked'])==(1082,8,1360)
  script('6156_axis_actual_unselected_row_negative.py',[prefix+'_matrix.bin',str(prop),positive,prefix+'_negative'],axis['label']+'_actual_negative')
  script('6198_tau4_axis_necessary_kernel_Pzero.py',[prefix+'_source.json',prefix+'_matrix.json',positive,prefix+'_empty_chart'],axis['label']+'_full_kernel_Pzero')
  empty=json.load(open(scratch/(prefix+'_empty_chart.json')));assert empty['status']=='PASS_FIXED_TAU4_AXIS_NECESSARY_LINEARS_FORCE_P_ZERO_EMPTY_ORIGINAL_CHART'
  assert empty['P']=='0'and len(empty['necessary_linear_forms'])==8 and len(empty['free_original_coordinate_indices'])==4
  axes.append({'k':axis['k'],'eight_native_all1360_rows':True,'full_four_kernel_original_Pzero':True,'same_proposal_actual_negative_rejected':True})
 script('6201_tau4_two_frame_closed_cover.py')
 cover=json.load(open(work/'6201_tau4_two_frame_closed_cover.json'))
 assert cover['status']=='PASS_TWO_UNIVARIATE_FRAMES_PLUS_BOTH_AXES_COVER_ENTIRE_TAU4_CURVE_EXCEPT_OLD_TRIPLE_AND_MINUSONE_FIBRES'
 assert cover['gcd_divides_k_kminus1_kplus1_kplus2_2kplus1']
 for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
 return {'status':'PASS_ENTIRE_DOUBLE_ROOT_TAU4_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS','scope':inp['scope'],'fresh_original228_terms_and_ALL495Pf_over_QQ_k':True,'both_univariate_frames':results,'source_combinations_only_constant_integer_combinations_of_original_vanishing_sources':True,'free_Pw_moved_left_not_assumed_zero':True,'both_full_four_kernels_original_P_identically_zero':True,'independent_axes':axes,'all_closed_denominator_cover':cover,'k_equals_plusminus1_covered_by_complete_parents':True,'all_r_cuberoots_and_t_signs_covered_by_unit_congruence':True,'both_Nakayama_signs':True,'other_chart_coverage_asserted':False,'entire_candidate_emptiness_at_k_plusminus1_asserted':False,'CAS_or_FireFly_invoked':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'stages':stages,'seconds':time.monotonic()-st}
