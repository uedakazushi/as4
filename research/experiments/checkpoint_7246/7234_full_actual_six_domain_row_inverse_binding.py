from pathlib import Path
import os,threading,hashlib,json,subprocess,time
start=time.monotonic();parent=json.load(open('work/7217_full_actual_six_row_inverse_binding.json'));native=json.load(open('work/7232_actual_six_domain_row_projection_report.json'));assert native['remaining_rows']==286 and native['all_actual_augmented_row_ZZ_identities']==3864;literal=Path('work/7223_six_triangular_independent_literal_relations.txt');child=Path('work/7232_actual_six_domain_row_projection_factorized.bin.gz');child_sha=hashlib.file_digest(child.open('rb'),'sha256').hexdigest();fifo=Path('work/7234_full_domain_parent_inverse_fifo.gz');assert not fifo.exists();os.mkfifo(fifo,0o600);digest={}
def readhash():
 try:
  h=hashlib.sha256();n=0
  with fifo.open('rb')as f:
   while b:=f.read(1<<20):h.update(b);n+=len(b)
  digest.update(sha256=h.hexdigest(),bytes=n)
 except BaseException as e:digest['error']=repr(e)
thread=threading.Thread(target=readhash,daemon=True);thread.start()
try:
 with open('work/7234_full_actual_domain_inverse_native.txt','w')as log:p=subprocess.run(['work/7227_inverse_R15_domain_row_projection',str(child),str(literal),str(fifo),'work/7234_full_actual_domain_inverse_native.json'],stdout=log,stderr=subprocess.STDOUT,timeout=600)
 thread.join(15);assert p.returncode==0 and not thread.is_alive()and'error'not in digest,(p.returncode,digest);inverse=json.load(open('work/7234_full_actual_domain_inverse_native.json'));assert inverse['raw_sha256']==parent['child_raw_sha256'];assert digest['sha256']==parent['child_compressed_sha256']and digest['bytes']==parent['child_compressed_bytes'];assert inverse['restored_entry_records']==native['deleted_entry_records']
 r=dict(status='PASS_ACTUAL_SIX_TRIANGULAR_COEFFICIENT_DOMAIN_ROW_PROJECTION_ALL_ZZ_AND_ENTIRE_PARENT_RAW_COMPRESSED_BYTE_INVERSE',parent=parent['child'],parent_raw_sha256=inverse['raw_sha256'],parent_compressed_sha256=digest['sha256'],parent_compressed_bytes=digest['bytes'],child=str(child),child_compressed_sha256=child_sha,child_compressed_bytes=child.stat().st_size,child_raw_sha256=native['output_raw_sha256'],literal_relations=str(literal),literal_relations_sha256=hashlib.sha256(literal.read_bytes()).hexdigest(),all_actual_augmented_ZZ_identities=3864,actual_target_plus_one_negative_count=18,independent_actual_target_negatives='work/7224_actual_thirteen_rechecked_report.json',native_inverse_report=inverse,rows=286,nonzero_sources=640,stored_sources=641,three_targets_still_nonzero=True,unknown_polynomial_divisions_verified_exact_no_unknown_localization=True,special_fiber_converse_not_claimed=True,uniform_R15_membership_and_universal_positive_lift_preserved=True,no_rescaling_retained_coefficients=True,scope='Exact triangular nonzero-coefficient domain row projection only. Unknownk+2/2k+1notunits. UniformR15membership equivalent; universalpositivewitness lifts allclosedpointsinclunknownfactorzeros. Specialfiberconversenotclaimed. Notglobalnecessity/fullclassification.',seconds=time.monotonic()-start);Path('work/7234_full_actual_six_domain_row_inverse_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
finally:
 if fifo.exists():fifo.unlink()
