from pathlib import Path
import os,json,sys,importlib,subprocess,hashlib,shutil
sys.path.insert(0,'work');cache=importlib.import_module('8084_complete_source_compressed_cache_loader');snap=importlib.import_module('8097_verified_compressed_snapshot_helper')
base='/tmp/as4-research/8097_snapshot_control';old='/tmp/as4-research/8072_graph_controls_mixed_G24.json';d=json.load(open(old));R=json.load(open('/tmp/as4-research/8068_zero_aux_entire_auxiliary_source_zero_G_report.json'))
parentfd=cache.materialize(d['parent_image'],d['input_raw_sha256'],d['input_RAW_bytes'],'work/8097_parent');parent=Path(base+'_parent.bin.zst');assert not parent.exists();os.lseek(parentfd,0,os.SEEK_SET)
with parent.open('xb')as out:shutil.copyfileobj(os.fdopen(os.dup(parentfd),'rb'),out)
# Parent hints must still pass every expected logical RAW byte and SHA.
hinted=base+'_hinted.json';hint=dict(d);hint.update(parent_image=base+'_missing_durable_image.json',verified_parent_physical_cache=str(parent));Path(hinted).write_text(json.dumps(hint));fd=cache.materialize(hinted,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8097_hint_success');os.close(fd)
# Missing hint falls back to the complete durable parent graph.
hint.update(parent_image=d['parent_image'],verified_parent_physical_cache=base+'_missing_cache.zst');Path(hinted).write_text(json.dumps(hint));fd=cache.materialize(hinted,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8097_hint_fallback');os.close(fd)
# An existing wrong hint cannot bypass the expected full-parent RAW SHA.
wrong=Path(base+'_wrong_hint.bin.zst');wrong.write_bytes(subprocess.check_output(['zstd','-q','-c'],input=b'wrong parent'))
hint['verified_parent_physical_cache']=str(wrong);Path(hinted).write_text(json.dumps(hint));before=len(list(Path('/proc/self/fd').iterdir()))
try:fd=cache.materialize(hinted,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8097_hint_negative')
except subprocess.CalledProcessError:pass
else:os.close(fd);raise AssertionError('wrong hint accepted')
assert len(list(Path('/proc/self/fd').iterdir()))==before and parent.exists()
child=cache.materialize(old,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8097_child');vc='work/8097_actual_V';wc='work/8097_actual_W';trace=d['literal_trace_file'];vargs=None
with cache.alias(parentfd)as p,cache.alias(child)as q:
 subprocess.run(['work/7986_codec',p,trace,q,vc,d['input_raw_sha256'],d['literal_trace_raw_sha256'],d['output_raw_sha256'],'verify'],pass_fds=[parentfd,child],check=True,capture_output=True)
os.close(child);receipt='work/8097_actual_child_delete.json';Path(receipt).write_text(json.dumps(dict(status='ACTUAL_VERIFIED_COMPRESSED_CHILD_CLOSED_BEFORE_FRESH_W',raw_sha256=d['output_raw_sha256'])))
child=cache.new_cache()
with cache.alias(parentfd)as p:subprocess.run(['work/8083_materialize_trace24_compressed',p,trace,f'/proc/self/fd/{child}',wc,d['input_raw_sha256'],d['literal_trace_raw_sha256'],d['output_raw_sha256'],'restore'],pass_fds=[parentfd,child],check=True,capture_output=True)
identity=cache.seal_and_check(child,d['output_raw_sha256'],d['output_RAW_bytes'],'work/8097_child_seal');descriptor='work/8097_snapshot_toy_complete_image.json';D=dict(d);D.update(actual_full_output_verification=vc+'.json',actual_deleted_compressed_output_restoration=wc+'.json',actual_compressed_child_deletion_receipt=receipt);Path(descriptor).write_text(json.dumps(D))
# A missing actual deletion receipt must stop before the parent is retired.
bad=dict(D);bad.pop('actual_compressed_child_deletion_receipt');Path(descriptor).write_text(json.dumps(bad))
try:snap.save_snapshot(parent,d['parent_image'],child,descriptor,R,identity,base+'_must_not_write','8097_missing_receipt')
except KeyError:pass
else:raise AssertionError('missing deletion receipt accepted')
assert parent.exists()
Path(descriptor).write_text(json.dumps(D));final,report=snap.save_snapshot(parent,d['parent_image'],child,descriptor,R,identity,base,'8097_snapshot_toy');assert final.is_file()and report['status'].startswith('PASS_')and not parent.exists()
assert hashlib.file_digest(final.open('rb'),'sha256').hexdigest()==identity['compressed_sha256'];os.close(child);os.close(parentfd)
Path('work/8097_snapshot_and_parent_hint_controls.json').write_text(json.dumps(dict(status='PASS_COMPRESSED_PARENT_HINT_FULL_SHA_ENFORCED_DURABLE_FALLBACK_NO_FD_LEAK_AND_SNAPSHOT_ACTUAL_V_DELETE_W_BEFORE_PARENT_RETIRE',correct_hint_full_RAW_verified=True,missing_hint_durable_fallback_verified=True,wrong_existing_hint_rejected_without_FD_leak=True,missing_child_deletion_receipt_rejected_before_parent_unlink=True,actual_native_V_child_delete_fresh_W_before_snapshot=True,already_verified_compressed_bytes_copied_and_independently_decoded=True),indent=2)+'\n');print('COMPRESSED_SNAPSHOT_AND_PARENT_HINT_CONTROLS_PASS')
