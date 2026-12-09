from pathlib import Path
import hashlib,json,subprocess,datetime
records=[]
for filename,audit,prefix in [('work/6858_after_sparse_rows_unit_prefix_factorized.bin.gz','work/6889_exact_row_drop_serialized_bytes_audit.json','input'),('work/6883_higher_sample_actual_sparse_row_reduction_factorized.bin.gz','work/6887_exact_row_drop_serialized_bytes_audit.json','output')]:
 p=Path(filename);r=json.load(open(audit));assert r[prefix]==str(p)
 assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
 for root in ['research_inputs','code']:
  q=subprocess.run(['rg','-l','-F',p.name,root],capture_output=True,text=True);assert q.returncode==1,(p,q.stdout)
 h=hashlib.file_digest(p.open('rb'),'sha256').hexdigest();assert h==r[prefix+'_compressed_sha256']
 records.append(dict(path=str(p),bytes=p.stat().st_size,sha256=h,uncompressed_sha256=r[prefix+'_uncompressed_sha256'],audit=audit,regeneration='6858: rerun literal11pivot block from retained6853 using6798; 6883: rerun6852 on retained6853 and6859candidatefile. Exact literal witnesses, all source/header/scripts/reports and independent audits retained. Later row projection6886 is latest retained input.'))
report=dict(status='CHECKED_TWO_SUPERSEDED_REGENERABLE_EXPLORATORY_BRANCH_CACHES_REMOVED',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),records=records,total_bytes=sum(r['bytes']for r in records),retained_input='work/6853_actual_large_sparse_row_reduction_factorized.bin.gz',retained_latest='work/6886_latest_transported_row_reduction_factorized.bin.gz',frozen_formal_witnesses_unchanged=True)
Path('work/6904_removed_branch_caches.json').write_text(json.dumps(report,indent=2)+'\n')
for r in records:Path(r['path']).unlink()
print(report['status'],report['total_bytes'])
