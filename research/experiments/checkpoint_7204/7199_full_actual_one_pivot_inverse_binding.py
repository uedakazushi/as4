from pathlib import Path
import os,threading,hashlib,json,subprocess,time
start=time.monotonic();parent=json.load(open('work/7184_actual_primary_R15_extension_binding.json'));native=json.load(open('work/7195_actual_new_unit_one_pivot_report.json'));assert native['status'].startswith('PASS_ONE_ACTUAL_KNOWN15_UNIT');child=Path('work/7195_actual_new_unit_one_pivot_factorized.bin.gz');child_sha=hashlib.file_digest(child.open('rb'),'sha256').hexdigest();fifo=Path('work/7199_full_parent_R15_inverse_fifo.gz');assert not fifo.exists();os.mkfifo(fifo,0o600);digest={}
def readhash():
 try:
  h=hashlib.sha256();n=0
  with fifo.open('rb')as f:
   while b:=f.read(1<<20):h.update(b);n+=len(b)
  digest.update(sha256=h.hexdigest(),bytes=n)
 except BaseException as e:digest['error']=repr(e)
thread=threading.Thread(target=readhash,daemon=True);thread.start()
try:
 with open('work/7199_full_actual_inverse_native.txt','w')as log:p=subprocess.run(['work/7193_inverse_one_fifteen_unit_pivot',str(child),'work/7195_actual_new_unit_one_pivot',str(fifo),'work/7199_full_actual_inverse_native.json'],stdout=log,stderr=subprocess.STDOUT,timeout=600)
 thread.join(15);assert p.returncode==0 and not thread.is_alive()and'error'not in digest,(p.returncode,digest);inverse=json.load(open('work/7199_full_actual_inverse_native.json'));assert inverse['raw_sha256']==parent['native_all_actual_integer_factor_report']['output_raw_sha256'];assert digest['sha256']==parent['output_compressed_sha256']and digest['bytes']==parent['output_compressed_bytes'];assert native['actual_target_integer_plus_one_rejected_count']==3
 r=dict(status='PASS_ACTUAL_ONE_KNOWN15_UNIT_PIVOT_ALL_GAUSSIAN_ZZ_IDENTITIES_AND_ENTIRE_ORIGINAL_PARENT_RAW_COMPRESSED_BYTES_INVERSE',parent='work/7184_actual_fifteen_unit_extension_factorized.bin.gz',parent_raw_sha256=inverse['raw_sha256'],parent_compressed_sha256=digest['sha256'],entire_parent_compressed_bytes=digest['bytes'],child=str(child),child_compressed_sha256=child_sha,child_compressed_bytes=child.stat().st_size,child_raw_sha256=native['output_raw_sha256'],all_actual_Gaussian_ZZ_identities=native['all_actual_Gaussian_ZZ_cell_identities'],actual_target_integer_plus_one_negative_count=3,literal_pivot='work/7195_actual_new_unit_one_pivot_literal_pivot.bin.gz',literal_multipliers='work/7195_actual_new_unit_one_pivot_literal_multipliers.bin.gz',inverse_manifest='work/7195_actual_new_unit_one_pivot_inverse_manifest.txt',native_inverse_report=inverse,child_nonzero_sources=native['nonzero_source_count_after'],child_stored_sources=native['stored_source_count_after'],child_rows=native['remaining_rows'],child_target_unknown_terms=native['target_unknown_numerator_terms'],scope='One exact known-unit Gaussian prefix only. Three targets remain NONZERO; no global necessity or completeclassification.',seconds=time.monotonic()-start);Path('work/7199_full_actual_one_pivot_inverse_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
finally:
 if fifo.exists():fifo.unlink()
