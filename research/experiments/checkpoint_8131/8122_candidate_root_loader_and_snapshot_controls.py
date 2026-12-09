from pathlib import Path
import json,os,sys,importlib,hashlib,subprocess,gzip
sys.path.insert(0,'work');cache=importlib.import_module('8122_candidate_source_pool_compressed_loader');rawcache=importlib.import_module('8072_complete_source_cache_loader_bounded_graph');snapshot=importlib.import_module('8122_candidate_pool_RAW_snapshot_helper')
base='/tmp/as4-research/8122_candidate_root_v2';selection=json.load(open('/tmp/as4-research/8117_source_selection.json'));P=json.load(open('/tmp/as4-research/8118_subset_report.json'));descriptor='work/8122_toy_subset_complete_image.json'
d=dict(kind='source_subset_candidate_root',full_parent_image='/tmp/as4-research/8122_full_parent.bin.gz',verified_full_parent_physical_cache='/tmp/as4-research/8116_sparse_pool_v3_full_input.gz',full_parent_raw_sha256=P['input_raw_sha256'],full_parent_RAW_bytes=P['input_RAW_bytes'],source_list_file=selection['source_list_file'],source_list_raw_sha256=selection['source_list_raw_sha256'],output_raw_sha256=P['output_raw_sha256'],output_RAW_bytes=P['output_RAW_bytes'],sources=P['sources'],targets=P['targets']);Path(descriptor).write_text(json.dumps(d))
Path(d['full_parent_image']).write_bytes(Path(d['verified_full_parent_physical_cache']).read_bytes())
fd=cache.materialize(descriptor,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8122_subset_root_restore');cache_dir=Path('work/8121_candidate_source_pool_cache');cache_dir.mkdir(exist_ok=True);parent=cache_dir/'8122_discovery_toy_parent_v2.bin.zst';assert not parent.exists();os.lseek(fd,0,os.SEEK_SET);parent.write_bytes(os.read(fd,os.fstat(fd).st_size));os.close(fd)
# Missing physical hint must regenerate the full parent through its complete image.
d['verified_full_parent_physical_cache']='/tmp/as4-research/8122_missing.zst';Path(descriptor).write_text(json.dumps(d));fd=cache.materialize(descriptor,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8122_full_parent_fallback');os.close(fd)
# Wrong existing hint is rejected by full-parent context/SHA without descriptor leak.
bad=dict(d);bad['verified_full_parent_physical_cache']='/tmp/as4-research/8116_sparse_pool_v3_pool_root.gz';Path(descriptor).write_text(json.dumps(bad));before=len(list(Path('/proc/self/fd').iterdir()))
try:fd=cache.materialize(descriptor,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8122_bad_hint')
except subprocess.CalledProcessError:pass
else:os.close(fd);raise AssertionError('wrong full parent hint accepted')
assert len(list(Path('/proc/self/fd').iterdir()))==before;Path(descriptor).write_text(json.dumps(d))
# Existing pool native arithmetic may follow a selected-source root, with the full
# original source module retained throughout; the new loader restores that graph.
rawfd=rawcache.new_cache(2*1024**3-1);prefix=base+'_three_unit'
q=subprocess.run(['work/7997_raw_unit_producer',str(parent),prefix,d['output_raw_sha256'],'3','32','120',f'/proc/self/fd/{rawfd}'],pass_fds=[rawfd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr);R=json.load(open(prefix+'_report.json'));rawcache.seal_and_check(rawfd,R['output_raw_sha256'],R['output_raw_bytes'])
q=subprocess.run(['work/7986_codec',str(parent),prefix+'_trace.bin.gz',f'/proc/self/fd/{rawfd}',prefix+'_V',d['output_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],pass_fds=[rawfd],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr);raw=os.pread(rawfd,os.fstat(rawfd).st_size,0);os.close(rawfd)
rawfd=rawcache.new_cache(R['output_raw_bytes']);q=subprocess.run(['work/7995_materialize_trace24_RAW',str(parent),prefix+'_trace.bin.gz',f'/proc/self/fd/{rawfd}',prefix+'_W',d['output_raw_sha256'],R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],pass_fds=[rawfd],capture_output=True,text=True);assert q.returncode==0;rawcache.seal_and_check(rawfd,R['output_raw_sha256'],R['output_raw_bytes']);assert os.pread(rawfd,os.fstat(rawfd).st_size,0)==raw
childdesc='work/8122_toy_pool_unit_complete_image.json';E=dict(kind='literal_unit_trace24_complete_image',parent_image=descriptor,input_raw_sha256=d['output_raw_sha256'],input_RAW_bytes=d['output_RAW_bytes'],literal_trace_file=prefix+'_trace.bin.gz',literal_trace_raw_sha256=R['trace_raw_sha256'],output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],sources=R['output_source_count'],targets=3);Path(childdesc).write_text(json.dumps(E))
fd=cache.materialize(childdesc,R['output_raw_sha256'],R['output_raw_bytes'],'work/8122_mixed_root_G24');os.close(fd)
# Pool cache helper must reject a full-parent path outside its own cache directory.
fullparent=Path(d['full_parent_image']);h=hashlib.file_digest(fullparent.open('rb'),'sha256').hexdigest()
try:snapshot.save_snapshot(fullparent,descriptor,rawfd,childdesc,R,str(cache_dir/'must_not_write'),'8122_bad_parent')
except AssertionError:pass
else:raise AssertionError('full parent could be retired')
assert hashlib.file_digest(fullparent.open('rb'),'sha256').hexdigest()==h
final,report=snapshot.save_snapshot(parent,descriptor,rawfd,childdesc,R,str(cache_dir/'8122_discovery_toy_child_v2'),'8122_toy_pool_snapshot');assert final.is_file()and report['status'].startswith('PASS_')and not parent.exists();os.close(rawfd)
assert hashlib.file_digest(fullparent.open('rb'),'sha256').hexdigest()==h
Path('work/8122_candidate_pool_loader_snapshot_controls.json').write_text(json.dumps(dict(status='PASS_CANDIDATE_SUBSET_ROOT_AND_UNIT_GRAPH_FULL_RAW_RECOVERY_FULL_PARENT_HINT_FALLBACK_NEGATIVE_NO_FD_LEAK_AND_POOL_ONLY_CACHE_RECLAMATION',actual_subset_root_restored=True,full_parent_complete_image_fallback_verified=True,wrong_existing_full_parent_hint_rejected_no_FD_leak=True,mixed_source_subset_root_G24_full_RAW_recovered=True,native_pool_all_actual_V_and_actual_deleted_child_fresh_W=True,pool_snapshot_all_RAW_independent_decode_verified=True,attempt_to_retire_full_parent_outside_pool_cache_rejected=True,full_original_parent_bytes_unchanged=True),indent=2)+'\n');print('CANDIDATE_POOL_ROOT_AND_SNAPSHOT_CONTROLS_PASS')
