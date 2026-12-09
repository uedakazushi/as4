from pathlib import Path
import gzip,json,hashlib,subprocess,time,datetime
start=time.monotonic();p=Path('work/6983_actual_unknown_divisor_restore_factorized.bin.gz');old=json.load(open('work/6960_two_pivots_one_completion_independent.json'));r=json.load(open('work/6983_actual_unknown_divisor_restore_report.json'));assert r['sources']==645 and r['rows']==304 and r['all_remaining_column_coordinate_ZZ_identities_checked']==197640 and r['all_row_exact_quotients_ZZ_checked']==649
with gzip.open(p,'rb')as f:h=hashlib.file_digest(f,'sha256').hexdigest()
compressed=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();assert h==old['source_uncompressed_sha256']and compressed==old['source_file_sha256']
rootbinding=json.load(open('work/6982_four_row_projection_restore_full_bytes_binding.json'));parent=Path('work/6981_actual_four_row_projection_restore_factorized.bin.gz');records=[]
for q,expected in [(parent,rootbinding['compressed_sha256']),(p,compressed)]:
 assert hashlib.file_digest(q.open('rb'),'sha256').hexdigest()==expected
 assert not subprocess.check_output(['git','ls-files',str(q)])and subprocess.run(['git','check-ignore','-q',str(q)]).returncode==0
 for folder in ['research_inputs','code']:
  s=subprocess.run(['rg','-l','-F',q.name,folder],capture_output=True,text=True);assert s.returncode==1
 records.append(dict(path=str(q),bytes=q.stat().st_size,sha256=expected))
out=dict(status='PASS_ACTUAL_UNKNOWN_EXACT_DIVISOR_RECONSTRUCTION_ALL_ORIGINAL6919_RAW_AND_COMPRESSED_BYTES_IDENTICAL',result=str(p),compressed_sha256=compressed,uncompressed_sha256=h,reference='work/6960_two_pivots_one_completion_independent.json',all_forward_coordinate_ZZ_checks=197640,all_exact_row_quotient_ZZ_checks=649,whole_regeneration_chain=['6886kept ->6977literal7pivots3completions FULLoriginal6902bytesPASS6979','6977->6981fourinitialrowprojections FULLoriginal6912bytesPASS6982','6981->6983unknown2k+1exactdivisor FULLoriginal6919bytesPASS6984'],all_operators_in_R13_no_unknown_inversion=True,old_input6919_regeneration_demonstrated_on_actual_data=True,removed_replayed_exploratory_copies=records,retained_original_replay_root='work/6886_latest_transported_row_reduction_factorized.bin.gz',retained_current='work/6954_after_failed_export_retry_factorized.bin.gz',native_seconds=r['seconds'],seconds_for_integrity_and_SHA=time.monotonic()-start,time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Full actual char0 source/target regeneration byte audit, not merely finite tests. Unknown-divisor ancestor restricts descendants to uniform R13 membership lifts. No target-zero or classification conclusion.')
Path('work/6984_unknown_divisor_restore_full_bytes_binding.json').write_text(json.dumps(out,indent=2)+'\n')
for q in [parent,p]:q.unlink()
print(out['status'],h,flush=True)
