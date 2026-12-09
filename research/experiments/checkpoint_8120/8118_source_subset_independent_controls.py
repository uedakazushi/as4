from pathlib import Path
import json,sys,importlib,subprocess,hashlib,struct,gzip,os
sys.path.insert(0,'work');cache=importlib.import_module('8111_complete_source_compressed_loader_logical4');reader=importlib.import_module('8115_sparse_pool_R_circuit_compiler')
base='/tmp/as4-research/8118_subset';parent='/tmp/as4-research/8116_sparse_pool_v3_full_input.gz';selection=json.load(open('/tmp/as4-research/8117_source_selection.json'));spec=selection['source_list_file'];ih=selection['input_raw_sha256'];sh=selection['source_list_raw_sha256'];raw=gzip.open(parent,'rb').read();r=reader.Reader(raw);r.get(8);ns,nt=r.u32(),r.u32();segments={};cols=[]
for _ in range(ns+nt):
 start=r.p;key,_=r.col();segments[key]=raw[start:r.p];cols.append(key)
keys=selection['selected_source_keys'];expected=struct.pack('<IIII',0x41533456,21,len(keys),nt)+b''.join(segments[x]for x in keys+cols[ns:]);eh=hashlib.sha256(expected).hexdigest()
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr);return p
fd=cache.new_cache();run(['work/8118_materialize_candidate_source_subset',parent,spec,base,ih,sh,f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(base+'_report.json'));assert P['output_raw_sha256']==eh and P['output_RAW_bytes']==len(expected)==selection['predicted_pool_RAW_bytes_including_all_targets']and P['output_NN']==selection['predicted_pool_NN_including_all_targets']
identity=cache.seal_and_check(fd,eh,len(expected),'work/8118_subset_seal')
with cache.alias(fd)as actual:
 run(['work/8118_verify_restore_candidate_source_subset',parent,spec,actual,base+'_V',ih,sh,eh,'verify'],[fd]);decoded=subprocess.check_output(['zstd','-q','-f','-d','-c',actual],pass_fds=[fd]);assert decoded==expected
os.close(fd);fd=cache.new_cache();run(['work/8118_verify_restore_candidate_source_subset',parent,spec,f'/proc/self/fd/{fd}',base+'_W',ih,sh,eh,'restore'],[fd]);cache.seal_and_check(fd,eh,len(expected),'work/8118_subset_W_seal')
with cache.alias(fd)as path:assert subprocess.check_output(['zstd','-q','-f','-d','-c',path],pass_fds=[fd])==expected
run(['work/8118_verify_restore_candidate_source_subset',parent,spec,f'/proc/self/fd/{fd}',base+'_overwrite',ih,sh,eh,'restore'],[fd],False);os.close(fd);negative=['nonempty_sealed_output_overwrite']
for label,bad in [('coefficient_new_full_SHA',expected[:-1]+(b'8'if expected[-1:]!=b'8'else b'9')),('source_role_new_full_SHA',expected[:16]+struct.pack('<I',6000)+expected[20:])]:
 fd=os.memfd_create('as4_bad_subset_output',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);os.write(fd,bad);run(['work/8118_verify_restore_candidate_source_subset',parent,spec,f'/proc/self/fd/{fd}',base+'_'+label,ih,sh,hashlib.sha256(bad).hexdigest(),'verify'],[fd],False);os.close(fd);negative.append(label)
# Every byte of an unselected parent source is still covered by the full-parent SHA.
bad=bytearray(raw);start=raw.index(segments[50]);offset=start+len(segments[50])-1;bad[offset]=ord('8')if bad[offset]!=ord('8')else ord('9');p=base+'_bad_unselected_parent.gz';Path(p).write_bytes(gzip.compress(bad,mtime=0));fd=cache.new_cache();run(['work/8118_materialize_candidate_source_subset',p,spec,base+'_bad_parent',ih,sh,f'/proc/self/fd/{fd}'],[fd],False);os.close(fd);negative.append('unselected_parent_source_full_RAW_SHA_checked')
def txt(s):return reader.text(s)
def specraw(keys,ns=4):return struct.pack('<III',0x41533453,35,21)+txt(ih)+struct.pack('<III',ns,3,len(keys))+struct.pack('<'+'I'*len(keys),*keys)+struct.pack('<I',2**32-1)+txt('candidate_source_subset_all_parent_rows_and_targets_retained')
for label,blob in [('target_as_source',specraw([20,30,6000])),('missing_source',specraw([20,30,99])),('source_order_changed',specraw([30,20,40])),('duplicate_source',specraw([20,20,40])),('wrong_parent_source_count',specraw([20,30,40],3)),('empty_source_subset',specraw([]))]:
 p=base+'_'+label+'.bin';Path(p).write_bytes(blob);sha=hashlib.sha256(blob).hexdigest();fd=cache.new_cache();run(['work/8118_materialize_candidate_source_subset',parent,p,base+'_'+label,ih,sha,f'/proc/self/fd/{fd}'],[fd],False);os.close(fd);negative.append(label)
Path('work/8118_source_subset_controls.json').write_text(json.dumps(dict(status='PASS_ACTUAL_SOURCE_SUBSET_ROOT_ALL_SELECTED_SOURCE_TARGET_RAW_LITERAL_COPY_INDEPENDENT_V_ACTUAL_DELETE_FRESH_W_AND_NEGATIVES',full_parent_sources=4,selected_sources=3,targets=3,all_selected_parent_word_coordinates_retained=True,all_matrix_RAW_bytes_equal_independent_parent_column_slices=True,full_parent_source_and_target_SHA_including_unselected_columns_checked=True,selected_NN_and_RAW_size_equal_independent_prediction=True,actual_compressed_child_deleted_then_fresh_whole_subset_restored=True,negative_controls=negative,full_source_module_equality_not_claimed=True,actual_large_source_pool_not_yet_created=True),indent=2)+'\n');print('SOURCE_SUBSET_ACTUAL_ROOT_CONTROLS_PASS',negative)
