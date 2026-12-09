"""All closed coefficients on the tau=2 curve, in the original selected chart."""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from first_I_double_cubic_tau2_open_exclusion import verify_tau2_open_exclusion

def verify_tau2_all_closed_exclusion(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();scratch.mkdir(parents=True,exist_ok=True);base=scratch/'fresh_open';st=time.monotonic()
 parent_input=json.load(open(root/inp['open_parent_input']))
 parent_replay=verify_tau2_open_exclusion(root,parent_input,base)
 assert parent_replay['status']=='PASS_TAU2_EXPLICIT_OPEN_ORIGINAL_CHART_ALL_NON_AS_AND_TWO_GLOBAL_EXTRA_FAMILIES_ALL_CLOSED_PUNIT_NON_AS'
 work=base/'work';native=work/'6099_curve_exact_integer_rows';stages=[]
 for item in inp['additional_archive_sources']:
  raw=(root/item['archive']).read_bytes();data=gzip.decompress(raw)if item['gzip']else raw;assert hashlib.sha256(data).hexdigest()==item['uncompressed_sha256'];(work/item['scratch_name']).write_bytes(data)
 def run(command,label):
  with (work/(label+'.log')).open('w')as log:
   process=subprocess.Popen(list(map(str,command)),cwd=base,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
   for line in process.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
   assert process.wait()==0,('FRESH_ALL_CLOSED_TAU2_STAGE_FAILED',label)
  stages.append({'stage':label,'elapsed':time.monotonic()-st})
 def script(name,args=(),label=None):run([sys.executable,work/name,*args],label or name)
 def report(name):return json.load(open(work/(name+'.json')))
 def identities(paths,matrix,prefix,n,nt,nrows,sha):
  assert hashlib.sha256((base/(matrix+'.bin')).read_bytes()).hexdigest()==sha
  proposal=work/(prefix+'_proposal.txt')
  with proposal.open('w')as f:
   for path in paths:
    obj=json.load(gzip.open(root/path,'rt'));N=obj['cleared_residual_source_numerators'];D=obj['common_denominator'];assert len(N)==n
    for num in N:f.write('('+num+')/('+D+');\n')
  run([native,matrix+'.bin',proposal,'work/'+prefix,'4'],prefix+'_all_rows')
  data=report(prefix);assert data['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
  assert (data['source_functions_per_target'],data['targets'],data['all_rows_checked'])==(n,nt,nrows)
  return proposal,data
 positives=[];negatives=[]
 for spec in inp['additional_global_frames']:
  frame=work/(spec['label']+'_untrusted_combinations.json');frame.write_bytes(gzip.decompress((root/spec['combinations_archive']).read_bytes())if spec['combinations_archive'].endswith('.gz')else(root/spec['combinations_archive']).read_bytes())
  matrix='work/'+spec['label']+'_fresh_matrix'
  script('6284_rebuild_exact_source_combination_frame.py',['work/'+spec['source_builder'],str(frame),matrix,str(spec['actual_source_count']),str(spec['coordinate_count'])],spec['label']+'_fresh_original_source_combinations')
  proposal,data=identities(spec['integer_witnesses'],matrix,spec['positive_prefix'],spec['combined_basis_size'],spec['targets'],spec['all_rows'],spec['matrix_sha256']);positives.append(data)
  script(spec['negative_script'],[matrix+'.bin',str(proposal),'work/'+spec['positive_prefix'],'work/'+spec['negative_prefix']],spec['label']+'_actual_negative')
  negative=report(spec['negative_prefix']+'_control');assert negative['status']=='PASS_ACTUAL_UNIVARIATE_TAU2_UNSELECTED_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_PRECHECK_INTEGER_LITERAL';negatives.append(negative)
 script('6275_tau2_two_necessity_frame_closed_domain_gcd.py',['initial'],'initial_two_frame_closed_gcd')
 script('6275_tau2_two_necessity_frame_closed_domain_gcd.py',['middle'],'middle_two_frame_closed_gcd')
 script('6273_tau2_last_global_linear_and_natural_split.py')
 script('6274_tau2_natural_original12_quadric_split.py')
 script('6276_tau2_reverse_original12_quadric_split.py')
 from flint import fmpq,fmpq_poly
 def poly(v):return fmpq_poly(list(map(fmpq,v)))
 def radical(p):assert p;q=p//p.gcd(p.derivative());return q/q.leading_coefficient()
 geometry=radical(poly(report('6274_tau2_natural_original12_quadric_split')['geometry_unit_radical']).gcd(poly(report('6276_tau2_reverse_original12_quadric_split')['geometry_unit_radical'])))
 geom={'status':'PASS_TWO_EXACT_ORIGINAL_Q_GEOMETRY_MEMBERSHIP_DOMAINS_COVER_OUTSIDE_GCD','gcd_radical':list(map(str,geometry.coeffs()))};(work/'6276_tau2_two_geometry_domain_gcd.json').write_text(json.dumps(geom,indent=2)+'\n')
 initial=report('6275_tau2_initial_two_frame_closed_gcd');middle=report('6275_tau2_middle_two_frame_closed_gcd');last=report('6273_tau2_last_global_linear_and_natural_split')
 assert initial['all_rational_free_coefficients_exactly_equal']and middle['all_rational_free_coefficients_exactly_equal']
 assert last['all12_full_six_kernel_frame_identities']and last['all5_global_last_linear_frame_identities']
 # Include every parameter content divided out before the global final linear row.
 U=poly(initial['two_frame_gcd_radical'])*poly(middle['two_frame_gcd_radical'])*poly(last['two_last_necessity_scalar_gcd_radical'])*geometry
 for name in ['6218_tau2_nine_univariate_source','6233_tau2_six_univariate_source']:
  obj=report(name);U*=poly(obj['common_C_parameter_content'])
  for rec in obj['removed_parameter_contents_REQUIRE_UNIT']:
   if not rec.get('zero'):p=poly(rec['parameter_content']);assert p;U=U//U.gcd(p)*p
 U=radical(U);W=fmpq_poly([1]);closed_factors=[[0,1],[-1,1],[1,1],[2,1],[1,2],[-3,1],[-4,1],[1,0,1],[1,-1,1],[3,-2,1],[1,-6,18,-6,1]]
 for coeff in closed_factors:W*=fmpq_poly(coeff)
 W=radical(W);assert (U//U.gcd(W)).degree()==0,'UNCOVERED_CLOSED_PARAMETER_FACTOR'
 fixed_reports=[]
 for spec in inp['rational_fibres']:
  prefix='work/'+spec['prefix'];source=prefix+'_source';matrix=prefix+'_matrix';positive=spec['prefix']+'_positive'
  script('6183_fixed_k_tau_congruence_source.py',[spec['k'],'2',source],spec['prefix']+'_fresh_original_source')
  script('6148_axis_constant_combined_module.py',[source+'.json',matrix],spec['prefix']+'_matrix')
  proposal,data=identities(spec['integer_witnesses'],matrix,positive,1135,3,1360,spec['matrix_sha256'])
  script('6156_axis_actual_unselected_row_negative.py',[matrix+'.bin',str(proposal),'work/'+positive,prefix+'_negative'],spec['prefix']+'_negative')
  assert report(spec['prefix']+'_negative_control')['status']=='PASS_ACTUAL_AXIS_UNSELECTED_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_INTEGER_LITERAL'
  script('6210_tau2_initial_nine_model.py',[source+'.json',matrix+'.json','work/'+positive,prefix+'_nine'],spec['prefix']+'_full_nine')
  script('6211_tau2_fixed_small_linear_reduction.py',[prefix+'_nine.json',prefix+'_small'],spec['prefix']+'_full_five')
  script('6258_tau2_fixed_plane_line_global_root_cover.py',[prefix+'_small.json',spec['k'],prefix+'_cover'],spec['prefix']+'_exhaustive_plane_or_global_families')
  cover=report(spec['prefix']+'_cover');assert cover['status']=='PASS_FIXED_TAU2_AXIS_ALL_ORIGINAL_PUNIT_CANDIDATES_IN_PARENT_PLANE_OR_TWO_GLOBAL_NON_AS_FAMILIES';fixed_reports.append({'k':spec['k'],'all_original_conditions_and_full_kernel':True,'all_rows':data['all_rows_checked'],'two_distinct_global_roots_exhaust_line':cover['two_distinct_global_family_roots_exhaust_binary_quadric']})
 nf_reports=[]
 for tag in ['phi6','phi8']:
  output='work/fresh_'+tag
  script('6282_tau2_quadratic_exception_pipeline.py',[tag,output],'fresh_'+tag+'_all_conjugate_closed_fibres')
  obj=report('fresh_'+tag);assert obj['status']=='PASS_ALL_CLOSED_QUADRATIC_EXCEPTION_FIBRES_ORIGINAL_CANDIDATES_IN_NATURAL_NON_AS_FIVE_SPACE'
  assert obj['all_characteristic_zero_NF_QQ_block_solves_and_all_rows_verified']and obj['all_conjugate_k_roots_and_both_Naks_allr_Tchoices_covered'];nf_reports.append(obj)
 script('6277_tau2_last_quartic_exception_exact.py')
 quartic=report('6277_tau2_last_quartic_exception_exact');assert quartic['status']=='PASS_ALL_FOUR_CLOSED_LAST_QUARTIC_EXCEPTION_FIBRES_ORIGINAL_CANDIDATES_FORCED_IN_NATURAL_NON_AS_FIVE_SPACE'
 for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
 return {'status':'PASS_ENTIRE_TAU2_DOUBLE_ROOT_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_PUNIT_RANK6_CANDIDATES_NON_AS','scope':inp['scope'],'fresh_open_parent_all_sources_all_integer_rows_and_global_growth_replayed':{'status':parent_replay['status'],'seconds':parent_replay['seconds']},'new_constant_integer_source_combination_frames_freshly_rebuilt':True,'additional_all_row_integer_identities':[{k:r[k]for k in ['source_functions_per_target','targets','all_rows_checked','seconds']}for r in positives],'three_new_actual_unselected_same_proposal_negatives':negatives,'initial_two_frame_closed_gcd':initial,'middle_two_frame_closed_gcd':middle,'last_h3_monic_global_linear_and_two_scalar_gcd':last,'natural_original12_geometry_two_domain_gcd':geom,'all_unprocessed_unit_conditions_radical':list(map(str,U.coeffs())),'closed_cover_product_W':list(map(str,W.coeffs())),'closed_factors_ascending':closed_factors,'all_remaining_factors_divide_explicit_W_verified_without_factorization_oracle':True,'k0_invalid_kplusminus1_and_kplusminusi_by_proved_parents':True,'four_rational_exception_fibres':fixed_reports,'both_quadratic_exception_factors_all_conjugate_fibres':nf_reports,'quartic_exception_all_four_fibres':quartic,'both_Naks_all_r_and_T_root_choices':True,'entire_tau2_original_chart_classified_NONAS':True,'other_chart_coverage_asserted':False,'full_AS4_complete':False,'independent_audit':'pending','novelty':'unsearched','CAS_or_FireFly_invoked':False,'stages':stages,'seconds':time.monotonic()-st}
