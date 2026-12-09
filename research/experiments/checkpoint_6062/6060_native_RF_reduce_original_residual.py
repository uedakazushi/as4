"""Conditional exact NF proof; full GB verification is a separate obligation."""
from pathlib import Path
import json,hashlib,time,sys
code=Path('work/6057_native_RF_verify_compact_GB.py').read_text();prefix=code[:code.index("originals=json.load(open('work/5889_double_surface_conditional_model.json'))")];prefix=prefix.replace('1500000','5000000');ns={'__name__':'as4_original_residual_reducer'};exec(compile(prefix,'work/6057_native_RF_verify_compact_GB.py','exec'),ns);ns['verify_index']='original-Pf-residual';RF,PC=ns['RF'],ns['PC'];Zpoly=ns['fmpz_mpoly'];source_hash=ns['source_hash'];start=ns['start'];statepath=Path('work/6060_native_RF_original_residual_state.json');targetpath=Path('work/6058_original_Pf_residual.json');target=json.load(open(targetpath));target_hash=hashlib.sha256(json.dumps([target['source_sha256'],target['removed_global_content'],target['residual']]).encode()).hexdigest();controls=json.load(open('work/6059_original_residual_point_controls.json'));assert controls['status']=='PASS_RESIDUAL_POINT_MEMBERSHIP_AND_CORRUPTION_CONTROL_ONLY_NOT_GENERIC_PROOF'
if statepath.exists():
 s=json.load(open(statepath));assert s['source_sha256']==source_hash and s['target_sha256']==target_hash;f=ns['decode'](s['current_polynomial']);ns['reductions']=s['reductions'];print('ORIGINAL_RESIDUAL_RF_RESUME','reductions',ns['reductions'],'wterms',len(f),flush=True)
else:
 f={tuple(m):RF(Zpoly(p,PC))for m,p in target['residual']};print('ORIGINAL_RESIDUAL_RF_START','wterms',len(f),'parameterterms',sum(v.complexity()for v in f.values()),'seconds_load',time.monotonic()-start,flush=True)
def save(status,poly):
 gbpath=Path('work/6057_native_RF_GB4_state.json');gb=json.load(open(gbpath))if gbpath.exists()else{};gbpassed=gb.get('status')=='PASS_ALL_NATIVE_RF_TRUNCATED_GB4_AND_ORIGINAL_Q_GATES'and gb.get('source_sha256')==source_hash;report={'status':status,'source_sha256':source_hash,'generator_source':'work/6051_compact_GB_candidate_degree4.json','target_sha256':target_hash,'target_source':str(targetpath),'original_Pf_source_sha256':target['source_sha256'],'current_polynomial':ns['encode'](poly),'reductions':ns['reductions'],'current_w_terms':len(poly),'current_fraction_parameter_terms':sum(v.complexity()for v in poly.values()),'GB4_all_gates_passed_at_checkpoint':gbpassed,'arithmetic_stats':ns['arith'].STATS.copy(),'seconds_this_run':time.monotonic()-start,'scope':'NF0provesmembershipincompactcandidateideal ONLY. NeedindependentallGB4gates+positiveQ4rank433 toidentifywithoriginalQ4. ThenRdefinition/nonzeroD/content impliesPA0actualQ+Pfmembership andPunitA0necessary. Noallclosed/finalAS4 claim.'};tmp=statepath.with_suffix('.tmp');tmp.write_text(json.dumps(report,indent=2)+'\n');tmp.replace(statepath);return report
try:
 result=ns['reduce_poly'](f)
 if result:
  report=save('NONZERO_NATIVE_ORIGINAL_PF_RESIDUAL_NORMAL_FORM_NO_MEMBERSHIP_PROOF',result);print(report['status'],'wterms',len(result),'seconds',report['seconds_this_run'],flush=True)
 else:
  report=save('PASS_NATIVE_ORIGINAL_PF_RESIDUAL_ZERO_IN_COMPACT_CANDIDATE_IDEAL',result);print(report['status'],'reductions',report['reductions'],'GB4verified',report['GB4_all_gates_passed_at_checkpoint'],'seconds',report['seconds_this_run'],flush=True)
except ns['Pause'] as e:
 report=save('PAUSED_'+e.reason+'_ORIGINAL_PF_RESIDUAL_MEMBERSHIP_UNPROVED',e.poly);print(report['status'],'reductions',report['reductions'],'wterms',report['current_w_terms'],'fractionterms',report['current_fraction_parameter_terms'],'seconds',report['seconds_this_run'],flush=True)
