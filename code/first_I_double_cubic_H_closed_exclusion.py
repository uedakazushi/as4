"""Original all-closed H-curve exclusion, with L and flat-six containment proved.

Every new identity is checked over ZZ on all word rows. Prefix replays are
serial, source-bound and use only explicitly justified coefficient units.
"""
from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_double_cubic_closed_flat_six import verify_closed_flat_six
from first_I_double_cubic_generic_necessity import flint_flags

def sha(path):
 with Path(path).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_H_closed_exclusion(root,inp,scratch):
 root=Path(root).resolve();scratch=Path(scratch).resolve();started=time.monotonic()
 parent_input=json.load(open(root/inp['flat_six_parent_input']))
 parent=verify_closed_flat_six(root,parent_input,scratch/'flat_six_parent')
 assert parent['status']=='PASS_FIXED_FLAT_SIX_ALL_CLOSED_BIVARIATE_BASE_GLOBAL_J_NECESSARY_AND_ORIGINAL_CANDIDATES_NON_AS'
 work=scratch/'work';work.mkdir()
 for name in ['code','research_inputs','certificates','research']:(scratch/name).symlink_to(root/name,target_is_directory=True)
 hydrated={}
 def hydrate(items):
  for item in items:
   raw=(root/item['archive']).read_bytes();payload=gzip.decompress(raw)if item['gzip']else raw
   assert hashlib.sha256(payload).hexdigest()==item['uncompressed_sha256']
   path=work/item['scratch_name']
   if path.exists():assert path.read_bytes()==payload,('CONFLICTING_ARCHIVE_SOURCE',str(path))
   else:path.write_bytes(payload)
   hydrated[item['scratch_name']]=item['uncompressed_sha256']
 for path in inp['source_hydration_inputs']:hydrate(json.load(open(root/path))['archive_sources'])
 hydrate(inp['archive_sources']);stages=[]
 def run(command,label,expected=0):
  print('BEGIN_ORIGINAL_H_CLOSED',label,time.monotonic()-started,flush=True)
  with(work/(label+'.txt')).open('w')as log:
   p=subprocess.Popen(list(map(str,command)),cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
   for line in p.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
   assert p.wait()==expected,('ORIGINAL_H_STAGE_FAILED',label,str(scratch))
  stages.append({'label':label,'seconds':time.monotonic()-started})
 run([sys.executable,work/'6674_rebuild_original_H_sources.py'],'fresh_original_global_kernel_C_Q_Pf_L_B_H')
 fresh=json.load(open(work/'6674_fresh_original_H_source_binding.json'))
 assert fresh['status']=='PASS_FRESH_ORIGINAL_GLOBAL_KERNEL_N_C228_Q15_PF495_L_PHASES_NINE_B_AND_BOTH_H_SOURCES'
 assert fresh['source_hashes']==inp['source_expected_hashes']
 serial={}
 for key,source in [('seven','6611_H_complete_unit_primitive_prefix.cpp'),('nine','6676_serial_H_open_chart_unit_prefix.cpp')]:
  exe=work/('serial_H_'+key);run(['g++','-O2','-std=c++17',work/source,*flint_flags(root),'-o',exe],'compile_serial_'+key+'_unit_prefix');serial[key]=exe
 prefixes=[]
 for stage in inp['unit_prefixes']:
  if stage['source'].startswith('work/6642_')and not(work/'6642_H_PL_minus_two_source.bin').exists():
   run([sys.executable,work/'6642_original_H_chart_point_PL_sources.py'],'fresh_original_L_old_chart_hole_sources')
  assert sha(scratch/stage['source'])==stage['source_sha256']
  prefix=stage['prefix'];run([serial[stage['engine']],stage['source'],prefix,'7200',work/stage['pivots']],Path(prefix).name+'_serial_exact_replay')
  residual=scratch/(prefix+'_residual.bin');assert sha(residual)==stage['residual_sha256'],('FULL_RESIDUAL_BYTES_MISMATCH',prefix)
  report=json.load(open(scratch/(prefix+'_report.json')))
  assert report['stop']=='PRESCRIBED_PREFIX_COMPLETE'
  for key in ['unit_pivots','initial_sources','residual_sources','residual_rows','unit_factors','target_unit_scales']:
   assert report[key]==stage[key],('PREFIX_METADATA_MISMATCH',prefix,key)
  prefixes.append({'prefix':prefix,'unit_pivots':report['unit_pivots'],'residual_sha256':stage['residual_sha256'],'all_target_unit_scales_exact':True,'seconds':report['seconds']})
 run([sys.executable,work/'6677_extract_bare_H_residual.py'],'original708_subsystem_of_shared_full_Pf_prefix')
 assert sha(work/'6614_H_708_parallel_unit_prefix_residual.bin')==inp['bare708_residual_sha256']
 run([sys.executable,work/'6657_H_PB_four_exception_sources.py'],'fresh_four_original_PB_rational_exception_sources')
 integer=scratch/'flat_six_parent/work/integer_rows';assert integer.is_file()
 positives=[];negatives=[]
 for frame in inp['frames']:
  prefix=frame['proof_prefix'];matrix=work/frame['matrix']
  run([sys.executable,work/'6462_fixed_actual_frame_and_negative.py','frame',frame['source'],work/frame['selection'],'work/'+Path(frame['matrix']).stem],prefix+'_fresh_fixed_actual_source_frame')
  assert sha(matrix)==frame['matrix_sha256'],('ACTUAL_FRAME_BYTES_MISMATCH',frame['id'])
  proposal=work/(prefix+'_proposal.txt')
  with proposal.open('w')as f:
   for key,path in zip(frame['target_keys'],frame['integer_literals']):
    d=json.load(gzip.open(root/path,'rt'));assert d['target_key']==key
    for num in d['cleared_residual_source_numerators']:f.write('('+num+')/('+d['common_denominator']+');\n')
  run([integer,matrix,proposal,'work/'+prefix,'4'],prefix+'_all_word_rows_ZZ')
  report=json.load(open(work/(prefix+'.json')));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
  assert(report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(frame['sources'],3,frame['all_word_rows'])
  positives.append(dict(report,frame_id=frame['id']))
  negative=prefix+'_actual_nonminor_plus_one'
  run([sys.executable,work/'6462_fixed_actual_frame_and_negative.py','negative',matrix,'work/'+negative],negative+'_mutation')
  mutation=json.load(open(work/(negative+'.json')));assert mutation['all_source_bytes_unchanged']
  run([integer,'work/'+negative+'.bin',proposal,'work/'+negative+'_integer','4'],negative+'_reject',1)
  assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(mutation['row'])in(work/(negative+'_reject.txt')).read_text()
  negatives.append(dict(mutation,frame_id=frame['id'],same_positive_witness_used=True))
 run([sys.executable,work/'6628_old_original_L_domains_on_H.py'],'old_proved_original_L_domains_restricted_to_H')
 run([sys.executable,work/'6671_H_original_L_closed_domains.py'],'actual_old_new_original_L_all_closed_domain_cover')
 Lcover=json.load(open(work/'6671_H_original_L_closed_domains.json'));assert Lcover['status']=='PASS_EXACT_ORIGINAL_H_THREE_L_ALL_CLOSED_DOMAIN_COVER_COMPONENTS'and Lcover['actual_new_old_unknown_gcd_degree']==0
 run([sys.executable,work/'6656_H_PB_actual_closed_domain.py'],'actual_three_PB_integer_frame_domains')
 Bcover=json.load(open(work/'6656_H_PB_actual_closed_domain.json'));assert Bcover['remaining_bad_degree']==6
 # Four specialized proofs cover exactly every remaining actual denominator root.
 pc=fmpq_mpoly_ctx.get(('k','tau','unused'));x=fmpq_poly([0,1]);pointpoly=(x+2)*(x-7)*(5*x+43)*(2*x+1)**3
 from flint import fmpq
 bad=fmpq_poly(list(map(fmpq,Bcover['remaining_bad_coefficients'])));assert bad/bad.leading_coefficient()==pointpoly/pointpoly.leading_coefficient()
 pointreports=[]
 for frame in inp['frames']:
  if frame['kind']!='PB_rational_point':continue
  d=json.load(open(work/(frame['proof_prefix']+'.json')))
  for r in d['records']:
   lit=json.load(gzip.open(r['literal_path']if Path(r['literal_path']).is_absolute()else scratch/r['literal_path'],'rt'));D=fmpq_mpoly(lit['common_denominator'],pc);assert D and D.is_constant()
  pointreports.append(d)
 assert len(pointreports)==4
 B=json.load(open(work/'6594_original_nine_flat_B_targets.json'));assert B['B_G6_zero_all18components']and B['full_flat_six_kernel_all_k_unit_by_unit_pivots']
 for path,status in inp['parents'].items():assert json.load(open(root/path))['status']==status
 return {'status':'PASS_ALL_CLOSED_ORIGINAL_H_CURVE_PUNIT_RANK6_CANDIDATES_NON_AS_WITHOUT_L_OR_FLAT_SIX_ASSUMPTIONS','scope':inp['scope'],'fresh_flat_six_parent':parent,'fresh_original_source':fresh,'all_ten_serial_source_bound_exact_unit_prefix_replays':prefixes,'all_ten_actual_source_all_word_integer_positive_frames':positives,'all_ten_real_nonminor_plus_one_same_witness_negatives':negatives,'actual_all_closed_original_L_domain_cover':Lcover,'actual_PB_domain_cover':Bcover,'all_four_PB_rational_exception_integer_reports':pointreports,'global_B_unit_pivots_define_full_flat_six':B,'original_L_zero_assumed':False,'fixed_flat_six_containment_assumed':False,'generic_coefficient_D_nonzero_assumed':False,'all_closed_H_on_declared_S_base_covered':True,'other_coefficient_curves_or_Pzero_charts_covered':False,'full_AS4_complete':False,'CAS_or_FireFly_invoked_in_verification':False,'independent_audit':'pending','novelty':'unsearched','stages':stages,'seconds':time.monotonic()-started}
