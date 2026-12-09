"""All closed points of the additional double-root coefficient curve."""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_generic_necessity import flint_flags

def verify_all_closed_curve(root,inp,scratch):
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
   assert process.wait()==0,('FRESH_GAUSSIAN_STAGE_FAILED',label)
  stages.append({'stage':label,'elapsed':time.monotonic()-st})
 def script(name):run([sys.executable,work/name],name)
 native=work/'6168_gaussian_integer_all_rows'
 run(['g++','-std=c++17','-O2',work/'6168_gaussian_integer_all_rows.cpp',*flint_flags(root),'-lz','-o',native],'Gaussian_integer_backend_compile')
 script('6164_k2plus1_gaussian_congruence_source.py')
 source=json.load(open(work/'6164_k2plus1_gaussian_source.json'));assert source['status']=='PASS_EXACT_QQ_I_ORIGINAL_C_UNIT_CONGRUENCE_AND_ALL495_PFAFFIANS_SOURCE_ONLY'
 assert source['all_original_N_terms_divisibility_verified']==228 and len(source['original_all495_Pf8'])==495
 script('6165_gaussian_constant_combined_module.py')
 meta=json.load(open(work/'6165_gaussian_combined_matrix.json'));assert meta['binary_sha256']==inp['Gaussian_matrix_sha256']
 assert (meta['source_rank'],meta['combined_rank'],meta['all_rows'])==(1119,1126,1360)
 assert meta['free_Pw_indices']==list(range(7))and meta['dependent_Pw_indices']==list(range(7,12))
 proposal=work/'6169_gaussian_proposals.txt'
 with proposal.open('w')as out:
  for a,path in enumerate(inp['Gaussian_integer_witnesses']):
   obj=json.load(gzip.open(root/path,'rt'));assert obj['target_key']==3007+a;D=int(obj['common_denominator']);N=obj['cleared_gaussian_source_numerators'];assert D>0 and len(N)==1126
   for re,im in N:out.write(str(int(re))+'/'+str(D)+' '+str(int(im))+'/'+str(D)+'\n')
 positive=work/'6169_gaussian_integer_positive'
 run([native,work/'6165_gaussian_combined_matrix.bin',proposal,positive],'five_all1360_Gaussian_integer_identities')
 exact=json.load(open(str(positive)+'.json'));assert exact['status']=='PASS_EXACT_GAUSSIAN_INTEGER_ALL_SOURCE_ROWS'
 assert (exact['source_functions_per_target'],exact['targets'],exact['all_rows_checked'])==(1126,5,1360)
 script('6171_gaussian_actual_negative.py')
 negative=json.load(open(work/'6171_gaussian_actual_negative_control.json'));assert negative['status']=='PASS_ACTUAL_GAUSSIAN_UNSELECTED_IMAGINARY_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSAL_AND_INTEGER_LITERAL'
 script('6172_gaussian_seven_space.py')
 seven=json.load(open(work/'6172_gaussian_seven_model.json'));assert len(seven['necessary_linear_forms'])==5 and seven['free_original_coordinate_indices']==list(range(7))
 script('6173_gaussian_small_linear_reduction.py')
 small=json.load(open(work/'6173_gaussian_small_reduction.json'));assert small['final_coordinate_count']==4 and len(small['iterations'])==1
 it=small['iterations'][0];assert (it['variables_before'],it['selected_actual_source_count'],it['combined_basis_size'])==(7,196,200)
 assert len(it['identities'])==3 and all(r['all_degree4_rows_verified']==210 for r in it['identities'])
 assert it['free_Pw_indices']==[0,1,2,3] and it['dependent_Pw_indices']==[4,5,6]
 script('6174_gaussian_finite_candidates.py')
 finite=json.load(open(work/'6174_gaussian_four_candidate_RUR.json'));assert finite['status']=='PASS_EXACT_GAUSSIAN_ORIGINAL_CANDIDATES_EXACTLY_FOUR_REDUCED_PROJECTIVE_POINTS'
 assert finite['P_coprime_and_univariate_squarefree']and finite['all_original15Q_and_all495Pf_vanish_in_affine_quotient']
 assert len(finite['affine_standard_monomials'])==4 and len(finite['univariate_polynomial_Gaussian_coefficients'])==5
 script('6175_gaussian_plane_split.py')
 split=json.load(open(work/'6175_gaussian_plane_split.json'));assert split['status']=='PASS_EXACT_GAUSSIAN_FOUR_CANDIDATE_PLANE_AND_OUTSIDE_SPLIT'
 assert (split['plane_degree'],split['outside_degree'])==(2,2)and split['factor_multiplication_verified_natively']and not split['CAS_invoked']
 assert len(split['factors'])==4 and all(f['degree']==f['multiplicity']==1 for f in split['factors'])
 script('6176_gaussian_extra_two_growth.py')
 growth=json.load(open(work/'6176_gaussian_extra_two_growth.json'));assert growth['status']=='PASS_BOTH_GAUSSIAN_EXTRA_POINTS_BOTH_NAKS_NON_AS_DEGREE4_OBSTRUCTION'
 assert len(growth['candidates'])==4 and all(r['dimensions']=={'3':20,'4':37}for r in growth['candidates'])
 assert all(r['all_original15Q_and495Pf_zero']and r['exact_original_C_rank']==6 for r in growth['candidates'])
 assert {r['nakayama_sign']for r in growth['candidates']}=={1,-1}
 script('6177_gaussian_root_transport.py')
 transport=json.load(open(work/'6177_gaussian_root_transport.json'));assert transport['status']=='PASS_ALL_CUBE_ROOT_CHOICES_AND_T_SIGNS_TRANSPORT_BY_EXACT_DIAGONAL_GENERATOR_CHANGES'
 assert transport['symmetric_frame_identity_entries']==transport['alternating_frame_identity_entries']==96
 for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
 return {'status':'PASS_ENTIRE_KPLUSONE_DOUBLE_ROOT_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS','scope':inp['scope'],'fresh_original228_term_congruence_and_all495Pf':True,'Gaussian_integer_all1360_rows':exact,'actual_unselected_imaginary_row_negative':negative,'free_Pw_columns_moved_left_not_assumed_vanishing':True,'five_necessary_linears_full_seven_kernel':True,'three_more_necessary_linears_all210_integer_rows_full_four_kernel':True,'exceptional_k_squared_plus_one_exact_candidate_count_per_k_r_t_and_nak':4,'exceptional_candidates_reduced':True,'four_distinct_QQ_i_roots':split['factors'],'two_in_parent768_plane':True,'other_two_both_Naks_original_A3_A4':[r['dimensions']for r in growth['candidates']],'all_cube_root_choices_and_both_t_roots_covered':transport,'both_Nakayama_signs':True,'other_coefficients_covered_by_parent775':True,'CAS_or_FireFly_invoked':False,'other_chart_coverage_asserted':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'stages':stages,'seconds':time.monotonic()-st}
