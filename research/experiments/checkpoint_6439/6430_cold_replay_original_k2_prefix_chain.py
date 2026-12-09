from pathlib import Path
import subprocess,json,hashlib,time,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));one=ctx.constant(1)
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def unit_pair(u,factors):
 n=fmpq_mpoly(u.get('coefficient_k_numerator',u.get('QQscalar','1')),ctx);d=fmpq_mpoly(u.get('coefficient_k_denominator','1'),ctx)
 for f,e in zip(factors,u['factor_powers']):
  q=fmpq_mpoly(f,ctx)
  if e>0:n*=q**e
  elif e<0:d*=q**(-e)
 return n,d
records=[]
def run_stage(native,source,expected,prefix,pivots):
 print('START_COLD_EXACT_PRESCRIBED_STAGE',prefix,'seconds',time.monotonic()-st,flush=True)
 with open(prefix+'.txt','w')as f:subprocess.run([native,source,prefix,'1200',pivots],stdout=f,stderr=subprocess.STDOUT,check=True)
 a=json.load(open(expected+'_report.json'));b=json.load(open(prefix+'_report.json'));assert a['unit_pivots']==b['unit_pivots']and b['stop']=='PRESCRIBED_PREFIX_COMPLETE'
 assert sha(expected+'_residual.bin')==sha(prefix+'_residual.bin'),'COLD_RESIDUAL_BINARY_MISMATCH_'+prefix
 assert len(a['target_unit_scales'])==len(b['target_unit_scales'])==3
 for u,v in zip(a['target_unit_scales'],b['target_unit_scales']):
  assert u['key']==v['key'];an,ad=unit_pair(u,a['unit_factors']);bn,bd=unit_pair(v,b['unit_factors']);assert an*bd==bn*ad,'COLD_TARGET_EXACT_UNIT_MISMATCH'
 if 'inverted_coefficient_k_polynomials'in a:
  def normalized(items):
   out=set()
   for s in items:
    p=fmpq_mpoly(s,ctx);p/=p.leading_coefficient();out.add(str(p))
   return out
  assert normalized(a['inverted_coefficient_k_polynomials'])==normalized(b['inverted_coefficient_k_polynomials']),'COLD_INVERSE_LOG_ROOT_SET_MISMATCH'
 record={'prefix':prefix,'pivots':b['unit_pivots'],'residual_sources':b['residual_sources'],'all_source_and_target_residual_bytes_identical':True,'residual_sha256':sha(prefix+'_residual.bin'),'all_three_target_rational_units_exactly_equal':True,'native_seconds':b['seconds']};records.append(record);Path('work/6430_cold_replay_progress.json').write_text(json.dumps({'status':'PARTIAL_COLD_REPLAY_NOT_COMPLETE_SOURCE_PROOF','records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_COLD_EXACT_PRESCRIBED_STAGE',record,flush=True)
 return prefix+'_residual.bin'
assert json.load(open('work/6428_fresh_original_source_binding.json'))['status'].startswith('PASS_FRESH_ORIGINAL')
src='work/6428_fresh_original_k2_all_sources_three_L.bin'
for i,expected in enumerate(['work/6399_original_k2_early_known_curve_prefix','work/6400_original_k2_early_known_curve_prefix_stage2']):src=run_stage('work/6345_k2_known_curve_unit_prefix',src,expected,'work/6430_cold_known_stage'+str(i+1),expected+'_pivots.txt')
subprocess.run([sys.executable,'work/6403_rename_fixed_k2_tau_as_coefficient_parameter.py',src,'work/6430_cold_rational_tau_input'],check=True);src='work/6430_cold_rational_tau_input.bin';assert sha(src)==sha('work/6405_original_k2_rational_tau_input.bin')
stages=['work/6406_original_k2_rational_tau_field','work/6408_original_k2_rational_tau_field_stage2','work/6418_original_k2_parallel_field_stage3','work/6420_original_k2_parallel_field_stage4']
for i,expected in enumerate(stages):src=run_stage('work/6414_parallel_dense_rational_tau_field_prefix',src,expected,'work/6430_cold_field_stage'+str(i+1),expected+'_pivots.txt')
subprocess.run([sys.executable,'work/6421_select_small_univariate_frame.py',src,'work/6430_cold_small_univariate_frame'],check=True);assert sha('work/6430_cold_small_univariate_frame.bin')==sha('work/6421_small_univariate_frame.bin')
report={'status':'PASS_FRESH_ORIGINAL_K2_ALL_1044_PRESCRIBED_PIVOTS_ALL_RESIDUAL_BYTES_AND_TARGET_UNITS_AND_ACTUAL_SMALL_FRAME_BOUND','records':records,'all_original_source_and_L_fresh_binding_report':'work/6428_fresh_original_source_binding.json','all_selected_small_frame_bytes_equal':True,'actual_all_row_identity_report':'work/6425_small_frame_exact_all_rows.json','scope':'Closed cover/actual negative and old certificate/source pin audit remain separate obligations; full AS4 classification not asserted.','seconds':time.monotonic()-st};Path('work/6430_cold_original_prefix_binding.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
