from pathlib import Path
import json,gzip,hashlib,subprocess,os,importlib,time
cache=importlib.import_module('8144_nested_candidate_pool_compressed_loader')
snapshot=importlib.import_module('8249_pool_only_verified_compressed_snapshot')
old='/tmp/as4-research/7959_codec_multi_source_v2_extra1'
parent=old+'_input.gz';scalar=old+'_scalars.gz';ref=json.load(open(old+'_report.json'))
ih=hashlib.sha256(gzip.open(parent,'rb').read()).hexdigest();sh=hashlib.sha256(gzip.open(scalar,'rb').read()).hexdigest()
base='work/8249_compressed_pool_control';pool='work/8121_candidate_source_pool_cache';physical=Path(pool+'/8249_control_parent.bin.zst');assert not physical.exists()
subprocess.run(['zstd','-q','-3','--check','-c'],input=gzip.open(parent,'rb').read(),stdout=physical.open('xb'),check=True)
def run(args,fds=()):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert p.returncode==0,(args,p.stdout,p.stderr)
child=cache.new_cache();run(['work/8111_bounded_compressed_compound_Gauss_logical4',str(physical),scalar,base,ih,sh,'10','16',f'/proc/self/fd/{child}'],[child]);R=json.load(open(base+'_report.json'))
assert R['output_raw_sha256']==ref['output_raw_sha256'] and R['trace_raw_sha256']==ref['trace_raw_sha256']
cache.seal_and_check(child,R['output_raw_sha256'],R['output_raw_bytes'],base+'_P_seal')
vc=base+'_V'
with cache.alias(child)as out:run(['work/7958_codec',str(physical),base+'_trace.bin.gz',out,vc,ih,R['trace_raw_sha256'],R['output_raw_sha256'],'verify'],[child])
os.close(child);receipt=base+'_actual_compressed_child_deletion.json';Path(receipt).write_text(json.dumps(dict(status='ACTUAL_COMPRESSED_CHILD_CLOSED_BEFORE_FRESH_W',raw_sha256=R['output_raw_sha256']))+'\n')
child=cache.new_cache();wc=base+'_W';run(['work/8111_materialize_trace27_compressed_logical4',str(physical),base+'_trace.bin.gz',f'/proc/self/fd/{child}',wc,ih,R['trace_raw_sha256'],R['output_raw_sha256'],'restore'],[child])
identity=cache.seal_and_check(child,R['output_raw_sha256'],R['output_raw_bytes'],base+'_W_seal')
descriptor=base+'_complete_image.json';Path(descriptor).write_text(json.dumps(dict(kind='literal_multi_source_trace27_complete_image',parent_image=parent,output_raw_sha256=R['output_raw_sha256'],output_RAW_bytes=R['output_raw_bytes'],actual_full_output_verification=vc+'.json',actual_deleted_compressed_output_restoration=wc+'.json',actual_compressed_child_deletion_receipt=receipt))+'\n')
prefix=pool+'/8249_control_child';final,snap=snapshot.save_snapshot(physical,parent,child,descriptor,R,identity,prefix,'8249_compressed_pool_control',deadline=time.monotonic()+60)
assert final.exists()and not physical.exists()and snap['status'].startswith('PASS_')
full=Path(json.load(open('work/8121_sparse_source_candidate_chain.json'))['full_parent_matrix_file']);before=full.stat().st_size
try:snapshot.save_snapshot(full,parent,child,descriptor,R,identity,prefix+'_forbidden','8249_forbidden')
except AssertionError:pass
else:raise AssertionError('Full-source baseline must be rejected')
assert full.is_file()and full.stat().st_size==before;os.close(child)
Path('work/8249_pool_compressed_snapshot_certificate.json').write_text(json.dumps(dict(status='PASS_POOL_COMPRESSED_P_V_ACTUAL_CHILD_DELETE_FRESH_W_SNAPSHOT_ALL_RAW_IDENTICAL_REFERENCE_AND_FULLSOURCE_RETIRE_REJECT',parent_scope='pool-only',actual_destination_filesystem_free_space_used=True,compressed_physical_and_RAW_hashes_verified=True,actual_deleted_child_fresh_W=True,fullsource_parent_preserved=True),indent=2)+'\n');print('POOL_COMPRESSED_SNAPSHOT_CONTROLS_PASS')
