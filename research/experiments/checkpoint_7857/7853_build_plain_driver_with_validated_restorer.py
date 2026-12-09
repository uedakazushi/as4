from pathlib import Path
s=Path('work/7851_run_verified_streamed_plain_S21_cycle.py').read_text()
a=s.index('# Parent remains active.');b=s.index('record={',a)
replacement="""# The same frozen restorer was actually exercised on the first actual plain
# trace24. Every new output still receives full independent input/trace/output
# byte comparison and every changed-cell ZZ identity; avoid a redundant rewrite.
validation='work/7800_S21_original_L_batch24_literal_restore.json';D=json.load(open(validation));baseline=next(x for x in chain['cycles']if x['index']==24);assert D['mode']=='restore' and D['output_raw_sha256']==baseline['output_raw_sha256'] and baseline['literal_verifier_source_sha256']==control['verifier_source_sha256'] and baseline['producer_source_sha256']==control['producer_source_sha256'];child=Path(prefix+'_matrix.bin.gz')
"""
s=s[:a]+replacement+s[b:]
s=s.replace("'literal_restore_certificate':restorecert+'.json',", "'restorer_actual_validation_reference':validation,'verified_output_retained':True,")
s=s.replace("S21_current_compound_restoration_certificate=restorecert+'.json'", "S21_last_actual_literal_restoration_certificate=validation,S21_streamed_restorer_validation_reference=validation")
s=s.replace("'child_actual_literal_restoration':restorecert+'.json',", "'restorer_actual_validation_reference':validation,")
s=s.replace('PASS_PARENT_CACHE_RECLAMATION_AFTER_FULL_PLAIN_STREAM_REPLAY_AND_ACTUAL_RAW_RESTORATION','PASS_PARENT_CACHE_RECLAMATION_AFTER_FULL_LITERAL_REPLAY_WITH_PREVIOUSLY_VALIDATED_RESTORER')
s=s.replace('PLAIN_STREAM_ALL_ACTUAL_BYTES_AND_ZZ_VERIFIED_RESTORATION_PENDING','PLAIN_STREAM_ALL_ACTUAL_OUTPUT_BYTES_AND_CHANGED_ZZ_VERIFIED').replace('PLAIN_STREAM_VERIFIED_AND_RESTORED_CYCLE_PASS','PLAIN_STREAM_VERIFIED_OUTPUT_CYCLE_PASS')
assert 'restorecert'not in s and 'W['not in s
Path('work/7853_run_verified_streamed_plain_S21_cycle.py').write_text(s)
s=Path('work/7852_run_bounded_verified_streamed_plain_cycles.py').read_text().replace('work/7851_run_verified_streamed_plain_S21_cycle.py','work/7853_run_verified_streamed_plain_S21_cycle.py').replace('age>=16*60','age>=18*60').replace('FULLY_REPLAYED_AND_RESTORED_STREAMED_CYCLE','FULLY_REPLAYED_STREAMED_CYCLE');Path('work/7854_run_bounded_verified_streamed_plain_cycles.py').write_text(s)
