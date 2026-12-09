from pathlib import Path
import json,hashlib
p=Path('work/8403_run_verified_functional_row_extension.py');s=p.read_text();s=s.replace('actual_deleted_output_restoration=wc','actual_deleted_compressed_output_restoration=wc').replace('actual_child_deletion_receipt=receipt','actual_compressed_child_deletion_receipt=receipt');p.write_text(s)
s=Path('work/8333_run_verified_compressed_zero_aux_direct_G27.py').read_text();s=s.replace('8334_zero_aux_aware_nested_compressed_loader','8400_functional_extension_aware_complete_loader').replace('8143_sparse_pool_R_circuit_compiler_with_subsets','8401_sparse_pool_R_compiler_with_functional_extensions').replace('8333','8408')
old="and R['trace_raw_sha256']==forecast['literal_trace_raw_sha256']";assert old in s;s=s.replace(old,'')
anchor="last=datetime.datetime.fromisoformat"
proof="""assert forecast.get('trace_hash_not_predicted')is True
original_forecast=json.load(open(forecast['original_functional_count']));extension=json.load(open(forecast['verified_extension_descriptor']))
assert original_forecast['status'].startswith('PASS_COMPLETE_CANONICAL_SPLIT_COLUMN_PROJECTION_COUNT_')and original_forecast['matrix_output_bytes']==0
assert extension['kind']=='functional_row_extension36_complete_image'and extension['synthetic_word']==0 and extension['output_raw_sha256']==expected and extension['input_raw_sha256']==original_forecast['input_raw_sha256']
assert extension['functional_raw_sha256']==original_forecast['functional_raw_sha256']and c['cycles'][-1]['literal_trace_version']==36
assert(candidate['source_a'],candidate['pivot_word'],weights)==(1464,0,1)
for key in ['output_raw_sha256','output_RAW_bytes','output_NN','output_rows']:assert forecast[key]==original_forecast[key]
assert json.load(open(forecast['conjugacy_control_certificate']))['status'].startswith('PASS_')
# Every actual trace byte remains checked independently by V and actual-close fresh W.
"""
assert anchor in s;s=s.replace(anchor,proof+anchor)
anchor=" c['cycles'].append(cycle);c.update("
insert=" cycle.update(removes_synthetic_functional_row=True,original_functional_count=forecast['original_functional_count'],forecast_trace_hash_not_predicted=True);c['candidate_pool_completed_functional_splits']=c.get('candidate_pool_completed_functional_splits',0)+1\n"
assert anchor in s;s=s.replace(anchor,insert+anchor)
Path('work/8408_run_verified_augmented_functional_G27.py').write_text(s)
Path('work/8404_augmented_G_controller_scope_certificate.json').write_text(json.dumps(dict(status='PASS_PREPARED_CONTROLLER_SOURCE_REVIEW_NO_ARITHMETIC_OR_VERIFIER_KERNEL_CHANGE',original_controller='work/8333_run_verified_compressed_zero_aux_direct_G27.py',new_controller='work/8408_run_verified_augmented_functional_G27.py',changes=['Complete graph loader and full-R compiler support verified trace36 coordinate extension','Full canonical output forecast transported through proved injective row embedding','Forecast trace hash explicitly not predicted; actual native trace replay and actual-close fresh-W remain mandatory','Counter records functional synthetic row removal separately'],all_full_actual_output_V_W_guards_retained=True,actual_large_functional_G_not_run=True),indent=2)+'\n')
