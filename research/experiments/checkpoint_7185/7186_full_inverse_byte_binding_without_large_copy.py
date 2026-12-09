from pathlib import Path
import os,threading,hashlib,json,subprocess,time
start=time.monotonic();r=json.load(open('work/7184_actual_primary_R15_extension_binding.json'));assert r['status'].startswith('PASS_ACTUAL_PRIMARY_R15_EXTENSION');source=Path(r['output']);assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==r['output_compressed_sha256'];fifo=Path('work/7186_original13_inverse_fifo.gz');assert not fifo.exists();os.mkfifo(fifo,0o600);digest={}
def readhash():
 try:
  h=hashlib.sha256();count=0
  with fifo.open('rb')as f:
   while b:=f.read(1<<20):h.update(b);count+=len(b)
  digest.update(sha256=h.hexdigest(),bytes=count)
 except BaseException as e:digest['error']=repr(e)
thread=threading.Thread(target=readhash,daemon=True);thread.start()
try:
 with open('work/7186_full_actual_inverse.txt','w')as log:p=subprocess.run(['work/7182_inverse_r15_zero_step_to_r13',str(source),str(fifo),'work/7186_full_actual_inverse_native.json'],stdout=log,stderr=subprocess.STDOUT,timeout=360)
 thread.join(15);assert p.returncode==0 and not thread.is_alive()and'error'not in digest,(p.returncode,digest);native=json.load(open('work/7186_full_actual_inverse_native.json'));assert native['raw_sha256']==r['source_uncompressed_sha256'];assert digest['sha256']==r['source_compressed_sha256']and digest['bytes']==r['source_compressed_bytes'];assert native['entries']==r['native_all_actual_integer_factor_report']['all_entry_integer_factor_identities']
 q={'status':'PASS_ENTIRE_ACTUAL_R15_EXTENSION_INDEPENDENT_INVERSE_RECONSTRUCTS_ALL_OLD_R13_RAW_AND_COMPRESSED_BYTES_SHA256_EXACTLY','old_original_source':r['source'],'new_R15_source':r['output'],'all_original_unknown_numerator_ZZ_factor_identities':r['native_all_actual_integer_factor_report']['all_entry_integer_factor_identities'],'inverse_raw_sha256':native['raw_sha256'],'old_expected_raw_sha256':r['source_uncompressed_sha256'],'inverse_compressed_sha256':digest['sha256'],'old_expected_compressed_sha256':r['source_compressed_sha256'],'entire_compressed_byte_count':digest['bytes'],'all_keys_source_target_word_rows_rational_scalars_original13_powers_and_original_integer_coefficients_recovered_exactly':True,'new_two_factor_powers_nonnegative_no_unknown_division':True,'input_full_CRC_EOF_checked':native['all_input_EOF_CRC_checked'],'new_input_sha256':r['output_compressed_sha256'],'native_inverse_report':native,'actual_target_only_numerator_plus_one_negative':r['native_all_actual_integer_factor_report']['actual_target_unknown_numerator_constant_plus_one_rejected'],'no_additional_gigabyte_intermediate_file_written':True,'known_unit_parent':'formal788/permanent1011pin193.6906sec','scope':'Exactformat/localizationextensiononly. ZERO Gaussianpivots/current3PLtargetsstillnonzero. Notglobalnecessityorclassification.','seconds':time.monotonic()-start};Path('work/7186_full_actual_R15_inverse_byte_binding.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
finally:
 if fifo.exists():fifo.unlink()
