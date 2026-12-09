from pathlib import Path
import json,gzip,subprocess,sys
native=json.load(open('work/6425_small_frame_exact_all_rows.json'));assert native['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS' and native['all_rows_checked']==238 and native['targets']==3
den=[]
for r in native['records']:
 d=json.load(gzip.open(r['literal_path'],'rt'));assert d['target_key']==r['target_key'];den.append(d['common_denominator'])
meta={'inverted_coefficient_k_polynomials':den,'target_unit_scales':[],'residual_sources':84,'scope':'Actual all-row integer certificate denominators, not a field prefix report.'};Path('work/6426_small_frame_actual_denominators.json').write_text(json.dumps(meta,indent=2)+'\n')
reports=['work/6406_original_k2_rational_tau_field_report.json','work/6408_original_k2_rational_tau_field_stage2_report.json','work/6418_original_k2_parallel_field_stage3_report.json','work/6420_original_k2_parallel_field_stage4_report.json','work/6426_small_frame_actual_denominators.json']
subprocess.run([sys.executable,'work/6409_compare_old_k2_domain_with_recorded_tau_poles.py',*reports],check=True)
out=json.load(open('work/6409_old_new_tau_domain_gcd.json'));out['actual_native_all_rows_report']='work/6425_small_frame_exact_all_rows.json';out['scope']='Exact residual identities and univariate domain cover only; fresh original source binding, all prescribed prefix replays and actual negative control still required.'
Path('work/6426_small_frame_actual_closed_domain_cover.json').write_text(json.dumps(out,indent=2)+'\n')
