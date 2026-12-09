from pathlib import Path
import hashlib,json,subprocess,datetime
pairs=[('6813_actual_exact_row_reduction','6814_exact_row_drop_serialized_bytes_audit'),('6818_actual_exact_three_row_reduction','6820_exact_row_drop_serialized_bytes_audit'),('6832_rebased_actual_exact_three_row_reduction','6834_exact_row_drop_serialized_bytes_audit'),('6840_actual_exact_sparse_row_reduction','6841_exact_row_drop_serialized_bytes_audit')]
records=[]
for prefix,audit in pairs:
 p=Path('work')/(prefix+'_factorized.bin.gz');r=json.load(open('work/'+audit+'.json'));assert r['output']==str(p)
 assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
 for root in ['research_inputs','code']:
  q=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert q.returncode==1,(p,q.stdout)
 h=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();assert h==r['output_compressed_sha256']
 records.append(dict(path=str(p),bytes=p.stat().st_size,sha256=h,uncompressed_sha256=r['output_uncompressed_sha256'],all_retained_records_audit='work/'+audit+'.json',all_exact_row_reconstruction_witnesses_retained=True,reason='Superseded regenerable exploratory row projection. Regenerate forward from kept6802 using literal candidate/reducer traces, or reconstruct from later rows. No frozen input/code reference or formal proof binary.'))
report=dict(status='CHECKED_FOUR_SUPERSEDED_ROW_PROJECTION_CACHE_REMOVALS',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),retained_before_projection='work/6802_thirteen_unit_global_L_prefix_factorized.bin.gz',retained_latest_row_projection='work/6853_actual_large_sparse_row_reduction_factorized.bin.gz',retained_latest_unit_prefix='work/6858_after_sparse_rows_unit_prefix_factorized.bin.gz',records=records,total_bytes=sum(r['bytes']for r in records))
Path('work/6884_removed_row_projection_caches.json').write_text(json.dumps(report,indent=2)+'\n')
for r in records:Path(r['path']).unlink()
print(report['status'],report['total_bytes'],flush=True)
