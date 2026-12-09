from pathlib import Path
exec(Path('work/8388_split_column_functional_count_controls.py').read_text().split('for case,scale')[0])
import importlib
cache=importlib.import_module('8334_zero_aux_aware_nested_compressed_loader')
root='work/8396_original_input.gz';ih=hashlib.sha256(gzip.open(root,'rb').read()).hexdigest();ff='work/8396_functional.gz';fh=hashlib.sha256(gzip.open(ff,'rb').read()).hexdigest();reference=gzip.open('work/8396_augmented_input.gz','rb').read();expected=hashlib.sha256(reference).hexdigest();prefix='work/8398_v2_extension';negative=[]
def run(args,fds=(),okay=True):
 r=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(r.returncode==0)==okay,(args,r.stdout,r.stderr);return r
fd=cache.new_cache();run(['work/8397_extension_P',root,ff,prefix,ih,fh,'0',f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));assert P['output_raw_sha256']==expected and P['output_RAW_bytes']==len(reference)and P['output_rows']==4 and P['derived_nonzero_cells']==4
seal=cache.seal_and_check(fd,expected,len(reference),'work/8398_v2_P_seal',meta=dict(sources=4,targets=1));before=os.pread(fd,os.fstat(fd).st_size,0)
with cache.alias(fd)as output:run(['work/8397_extension_V_W',root,prefix+'_trace.bin.gz',output,prefix+'_V',ih,P['trace_raw_sha256'],expected,'verify'],[fd])
V=json.load(open(prefix+'_V.json'));assert V['original_cells_unchanged']==12 and V['all_derived_source_target_cell_ZZ']==5
# The existing verified child is actually removed before W receives a fresh descriptor.
os.close(fd);fd=cache.new_cache();run(['work/8397_extension_V_W',root,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}',prefix+'_W',ih,P['trace_raw_sha256'],expected,'restore'],[fd]);W=json.load(open(prefix+'_W.json'));restored=cache.seal_and_check(fd,expected,len(reference),'work/8398_v2_W_seal',meta=dict(sources=4,targets=1));assert os.pread(fd,os.fstat(fd).st_size,0)==before and seal['compressed_sha256']==restored['compressed_sha256']
with cache.alias(fd)as actual:
 # The independent bounded decoder already verified the full RAW SHA against every reference byte.
 # Reject all meaningful new hashes around altered actual data, not merely stale hash envelopes.
 original,_,_=decode(root);augmented,_,_=decode('work/8396_augmented_input.gz');trace_raw=gzip.open(prefix+'_trace.bin.gz','rb').read()
 def bad_image(label,changed):
  raw,_,_=canonical_matrix(changed,4);sha=hashlib.sha256(raw).hexdigest();p='work/8398_'+label+'_actual.gz';save(p,raw);tr=trace_raw.replace(expected.encode(),sha.encode());assert tr!=trace_raw;tp='work/8398_'+label+'_trace.gz';th=save(tp,tr)
  run(['work/8397_extension_V_W',root,tp,p,'work/8398_'+label,ih,th,sha,'verify'],okay=False);negative.append(label)
 changed={key:dict(c)for key,c in augmented.items()};changed[6000][0]+=1;bad_image('changed_target_derived_coordinate_with_all_new_hashes',changed)
 changed={key:dict(c)for key,c in augmented.items()};changed[20][16]+=1;bad_image('changed_original_source_coordinate_with_all_new_hashes',changed)
 for label,index,value in [('input_sha',5,'0'*64),('trace_sha',6,'0'*64),('output_sha',7,'0'*64),('mode',8,'invalid')]:
  args=['work/8397_extension_V_W',root,prefix+'_trace.bin.gz',actual,'work/8398_negative_'+label,ih,P['trace_raw_sha256'],expected,'verify'];args[index]=value;run(args,[fd],False);negative.append(label)
 run(['work/8397_extension_V_W',root,prefix+'_trace.bin.gz',f'/proc/self/fd/{fd}','work/8398_nonempty_restore',ih,P['trace_raw_sha256'],expected,'restore'],[fd],False);negative.append('restore_nonempty_sealed_child_forbidden')
 # All originals remain, so deleting the derived coordinate is a checked left inverse.
 for key,c in original.items():
  for w,value in c.items():assert S.cancel(augmented[key][w]-value)==0
os.close(fd)
for label,synthetic,func in [('existing_coordinate',256,ff),('duplicate_functional_row',0,'work/8388_unit_one_duplicate_functional_row.gz')]:
 h=hashlib.sha256(gzip.open(func,'rb').read()).hexdigest();badfd=cache.new_cache();run(['work/8397_extension_P',root,func,'work/8398_negative_'+label,ih,h,str(synthetic),f'/proc/self/fd/{badfd}'],[badfd],False);os.close(badfd);negative.append(label)
# Modified literal functional under a valid trace SHA must be checked against all output cells.
a=2*t+3;b=5*t+7
tr=struct.pack('<IIII',0x41533454,36,4,1)+txt(ih)+struct.pack('<QI',0,2)+item(16,a+1)+item(64,b)+struct.pack('<5I',10,20,30,282,6000)+struct.pack('<I',2**32-1)+txt(expected)+struct.pack('<II',4,1)+txt('injective_R_linear_functional_row_extension');tp='work/8398_changed_functional_trace.gz';th=save(tp,tr);run(['work/8397_extension_V_W',root,tp,'work/8396_augmented_input.gz','work/8398_changed_functional',ih,th,expected,'verify'],okay=False);negative.append('changed_functional_under_fresh_trace_hash')
Path('work/8398_functional_row_extension_independent_certificate.json').write_text(json.dumps(dict(status='PASS_INJECTIVE_FUNCTIONAL_ROW_EXTENSION_FULL_REFERENCE_BYTES_SEALS_NATIVE_ALL_CELL_V_ACTUAL_CLOSE_FRESH_W_AND_SEMANTIC_NEGATIVES',output_raw_sha256=expected,output_RAW_bytes=len(reference),all_source_target_derived_cells_checked=True,all_original_coordinates_identical=True,source_target_roles_preserved=True,checked_left_inverse_is_deleting_derived_coordinate=True,actual_P_child_closed_before_fresh_W=True,compressed_P_W_all_bytes_equal=True,physical_and_logical_limits_unchanged=True,negative_controls=negative,actual_large_module_operation_applied=False),indent=2)+'\n');print('FUNCTIONAL_ROW_EXTENSION_P_V_ACTUAL_DELETE_FRESH_W_CONTROLS_PASS',len(negative),flush=True)
