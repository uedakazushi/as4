from pathlib import Path
import json,importlib,copy
measure=importlib.import_module('8326_measure_zero_auxiliary_exact_output_size').measure;c=json.load(open('work/8121_sparse_source_candidate_chain.json'));results=[];rejected=0
for stem,needle in [('work/8265_pair_unit_preview0','8266_candidate_pool_cycle015'),('work/8221_quotient_unit_preview1','8222_candidate_pool_cycle013')]:
 P=json.load(open(stem+'.json'));P['_prefix']=stem;index=next(i for i,v in enumerate(c['cycles'])if needle in v['output_prefix']);cycle=c['cycles'][index];n0=c['cycles'][index-1]['output_RAW_bytes'];assert cycle['input_raw_sha256']==P['input_raw_sha256']
 size=measure(P,n0,P['source_a']);assert size['predicted_output_RAW_bytes']==cycle['output_RAW_bytes'];assert json.load(open(cycle['literal_replay_certificate']))['status'].startswith('PASS_')and json.load(open(cycle['literal_restore_certificate']))['status'].startswith('PASS_');results.append(dict(preview=stem,actual_verified_output_raw_sha256=cycle['output_raw_sha256'],actual_verified_output_RAW_bytes=cycle['output_RAW_bytes'],exact_prediction=size))
 for kind in ['wrong_literal_sha','nonempty_destination','too_tight_raw_bound','wrong_source_key']:
  bad=copy.deepcopy(P);limit=2*1024**3-1;source=P['source_a']
  if kind=='wrong_literal_sha':bad['literal_pivot_raw_sha256']='0'*64
  if kind=='nonempty_destination':bad['source_A_terms_before']=1
  if kind=='too_tight_raw_bound':limit=size['predicted_output_RAW_bytes']-1
  if kind=='wrong_source_key':source+=1
  try:measure(bad,n0,source,limit)
  except AssertionError:rejected+=1
  else:raise AssertionError('negative accepted '+kind)
P=json.load(open('work/8318_quadratic_unit0_full_preview.json'));P['_prefix']='work/8318_quadratic_unit0_full_preview';assert P['input_raw_sha256']==c['active_raw_sha256']
try:measure(P,c['cycles'][-1]['output_RAW_bytes'],P['source_a'])
except AssertionError:rejected+=1
else:raise AssertionError('current 3GB parent must be rejected by plain path')
forecast=json.load(open('work/8309_complete_linear_preview_report.json'));current=measure(P,forecast['predicted_output_RAW_bytes'],P['source_a'])
Path('work/8326_exact_zero_auxiliary_size_certificate.json').write_text(json.dumps(dict(status='PASS_EXACT_CANONICAL_EMPTY_SOURCE_BYTE_DELTA_AGREES_WITH_TWO_ACTUAL_P_V_W_MATRICES_AND_NINE_REJECTIONS',verified_actual_controls=results,negative_rejections=rejected,future_E_success_conditional_quadratic_unit_size_prediction=current,future_E_source_parent_not_yet_promoted=True,controller_arithmetic_kernels_unchanged=True),indent=2)+'\n');print('ZERO_AUX_EXACT_BYTE_SIZE_CONTROL_PASS',rejected,current)
