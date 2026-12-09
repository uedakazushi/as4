from pathlib import Path
import json,gzip,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_additional_linear_necessity';parent='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_ktwo_closed_three_linear_necessity';dest=Path('research/experiments/checkpoint_6463');dest.mkdir(exist_ok=True)
def sha(p):
 with open(p,'rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
names=['6461_fresh_conditional_A_source_and_four_frames.py','6462_fixed_actual_frame_and_negative.py','6348_prepare_conditional_additional_L_module.py','6348_conditional_additional_L_input.json','6431_specialize_conditional_A0_at_original_k2.py','6445_add_all_original_pfaffians_to_conditional_k2.py','6456_fixed_k2_tau3_all_pf_nine_target_source.py','6457_fixed_tau3_small_QQ_kernel_lifts.py','6459_fixed_tau3_direct_three_A_certificates.py','6453_conditional_k2_three_frame_closed_domain_gcd.py','6431_conditional_k2_known_unit_prefix_pivots.txt','6431_conditional_k2_known_unit_prefix_report.json','6446_conditional_k2_full_pf_prescribed_prefix_report.json','6433_conditional_k2_small_frame.json','6440_conditional_k2_alternative_frame.json','6447_conditional_k2_all_pf_frame.json']
for prefix in ['6438_conditional_k2_exact_all_rows','6443_conditional_k2_alternative_exact_all_rows','6449_conditional_k2_all_pf_exact_all_rows']:
 for i in range(3):names.append(prefix+'.target'+str(i)+'.literal.json.gz')
items=[]
for name in names:
 p=Path('work')/name;target=dest/name;compressed=p.stat().st_size>100000 and p.suffix!='.gz'
 if compressed:
  target=Path(str(target)+'.gz')
  with gzip.GzipFile(str(target),'wb',mtime=0)as f:f.write(p.read_bytes())
 else:shutil.copy2(p,target)
 items.append({'archive':str(target),'gzip':compressed,'scratch_name':name,'uncompressed_sha256':sha(p)})
expected={name:sha(Path('work')/name)for name in ['6431_conditional_original_k2_three_A.bin','6431_conditional_k2_known_unit_prefix_residual.bin','6446_conditional_k2_full_pf_prescribed_prefix_residual.bin','6433_conditional_k2_rational_tau_input.bin','6447_conditional_k2_all_pf_rational_tau_input.bin','6433_conditional_k2_small_frame.bin','6440_conditional_k2_alternative_frame.bin','6447_conditional_k2_all_pf_frame.bin','6459_fixed_tau3_direct_A_actual_frame.bin']}
Path('work/6463_closed_A_expected_artifacts.json').write_text(json.dumps(expected,indent=2)+'\n')
pp='research_inputs/'+parent+'.json';pins=dict(json.load(open(pp))['pinned_sha256']);parents={}
for suffix in ['ktwo_closed_three_linear_necessity','tau2_all_closed_AS_exclusion','tau4_all_closed_AS_exclusion','kplusone_curve_all_closed_exclusion']:
 p='certificates/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'+suffix+'_certificate.json';parents[p]=json.load(open(p))['status'];pins[p]=sha(p)
for p in [pp,'code/first_I_double_cubic_ktwo_closed_additional_linears.py','code/verify_'+slug+'.py']+[a['archive']for a in items]:pins[p]=sha(p)
old='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json';pins[old]=sha(old)
inp={'schema_version':1,'scope':'Original global N/P-unit rank-six chart, kappa=r^3=2 and all closed tau=T^2 nonzero. On the full original construction-L3 kernel, the three explicit additional polynomial rows A0,A1,A2 from parent769 are necessary outside tau2,4,9over2; the fixedtau3 denominator exception is included by direct constant integer identities. At tau2,4,9over2 AS objects are excluded by proved parents. No pilot denominator is assumed nonzero. This is AS necessity at all nonzero tau, not an all-rank6 extension at the three known exceptional coefficients. Closed marker geometry, kappa2 AS exclusion, other charts and fullAS4 remain open.','parents':parents,'pinned_sha256':pins,'archive_work_sources':items,'expected_artifact_sha256':expected,'additional_linear_forms':json.load(open(old))['additional_linear_forms'],'limitations':['Independent audit pending and novelty unsearched.','The proof uses all-row characteristic-zero integer identities; finite fields only guide selection of actual columns and never give a rank upper bound.','No closed marker geometry or kappa2 AS exclusion claimed.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n');print('PREPARED_WIP_CLOSED_ADDITIONAL_A_NATIVE_INPUT',len(pins),flush=True)
