from pathlib import Path
import json,hashlib
root=Path.cwd();slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kthree_all_closed_AS_exclusion';claims=json.load(open('research/CLAIMS.json'))['claims'];parents=[];pins={}
def sha(p):return hashlib.file_digest(Path(p).open('rb'),'sha256').hexdigest()
def pin(p,h=None):
 h=h or sha(p)
 if p in pins:assert pins[p]==h,('CONFLICTING_PIN',p)
 pins[p]=h
for n in[750,776,777,780,785,786,787]:
 c=claims[n-1]
 for e in c['evidence']:
  cert=e['path']
  if not cert.startswith('certificates/')or not cert.endswith('_certificate.json'):continue
  ip='research_inputs/'+Path(cert).name.replace('_certificate.json','.json');assert Path(ip).exists(),ip;obj=json.load(open(ip));done=json.load(open(cert));assert done['input_sha256']==sha(ip);parents.append({'id':c['id'],'input':ip,'certificate':cert,'status':done['status']})
  for path,h in obj['pinned_sha256'].items():pin(path,h)
  pin(ip);pin(cert)
  for proof in c['evidence']:
   if proof['path'].endswith('.tex'):pin(proof['path'])
kit=Path('research/experiments/checkpoint_7160_kthree_sourcekit');items=json.load(open(kit/'archive_manifest.json'))
for item in items:pin(item['archive'])
pin(str(kit/'all495_QQ_k_tau_normalizers.json'));pin(str(kit/'archive_manifest.json'))
archive=Path('research/experiments/checkpoint_7155');L=[[str(archive/f'7100_original_root_kappa3_all_closed_PL_cover.target{t}.frame{j}.normalized.json.gz')for t in range(3)]for j in range(2)];B=[[str(archive/f'7147_original_B_target{t}_witness{j}_normalized.json.gz')for t in range(3)]for j in range(3)]
for sets in[L,B]:
 for group in sets:
  for p in group:pin(p)
fresh=json.load(open('work/7158_fresh_global_original_L_residual_binding.json'));prefixes=fresh['all_three_exact_prefix_replays'];sources=['6307_two_parameter_original_all_source.bin','6308_two_parameter_unit_prefix_residual.bin','6309_two_parameter_unit_prefix_stage2_residual.bin'];stages=[]
for source,p in zip(sources,prefixes):stages.append({'prefix':p['prefix'],'input_name':source,'pivots_name':p['prefix']+'_pivots.txt','unit_pivots':p['unit_pivots'],'target_unit_scales':p['all12_target_unit_scales'],'residual_sha256':p['residual_sha256']})
transport='research/experiments/checkpoint_6683/6680_original_reflection_full_transport.py';pin(transport)
for p in ['code/first_I_double_cubic_kthree_closed_exclusion.py','code/first_I_double_cubic_kthree_sources.py','code/first_I_double_cubic_original_univariate_integer_rows.cpp','code/verify_'+slug+'.py','research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_KTHREE_ALL_CLOSED_AS_EXCLUSION.tex']:pin(p)
flat='research/experiments/checkpoint_5950/5906_conditional_six_free_model.json.gz';pin(flat)
obj={'schema_version':1,'scope':'ALL CLOSED T including0, allr/T roots, both Nakayama signs, ORIGINAL firstI double-root globalN/selectedPunit/rank6 chart with kappa3 or1/3. No originalL/B/flat6 assumed. OtherPzero/fullAS4/audit/noveltyopen.','parents':parents,'archive_sources':items,'all495_normalizers':str(kit/'all495_QQ_k_tau_normalizers.json'),'flat_six_frozen_model_archive':flat,'original_1665_plus12_raw_sha256':fresh['raw1665_plus12Pw_sha256'],'original_prefix_stages':stages,'composed_twelve_target_units':fresh['all12_composed_Pw_target_unit_scales'],'original_L_root_sha256':fresh['PL_residual_binary_sha256'],'L_unscaled_matrix_sha256':json.load(open('work/7090_original_root_unscaled_fixed_kappa3_allrows.json'))['output_sha256'],'B_unscaled_matrix_sha256':json.load(open('work/7124_full495_conditional_B_unscaled_kappa3_allrows.json'))['output_sha256'],'L_witness_sets':L,'B_witness_sets':B,'integer_source':'code/first_I_double_cubic_original_univariate_integer_rows.cpp','transport_source':transport,'pinned_sha256':pins,'limitations':['Original selected-Punit/rank6 chart only.','No other nonzero-T Pzero chart or full coefficient surface classification.','Independent proof audit and novelty search pending.','Frozen parent verifiers are not run or their certificates overwritten.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n');print('NEW_KTHREE_INPUT_PINS',len(pins),'FROZEN_PARENTS',len(parents))
