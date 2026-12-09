from pathlib import Path
import os,json,hashlib,subprocess,shutil,fcntl
def save_snapshot(parent_physical,parent_image,childfd,descriptor,R,prefix,name):
 assert Path(parent_physical).resolve().is_relative_to(Path("work/8121_candidate_source_pool_cache").resolve()) and parent_physical.suffix==".zst"
 assert Path(descriptor).is_file() and fcntl.fcntl(childfd,1034)==15 and os.fstat(childfd).st_size==R["output_raw_bytes"]
 # The retained original base and the complete parent/child operator images survive.
 retire=dict(status='OLD_PHYSICAL_PARENT_RECLAIMED_ONLY_AFTER_ALL_RAW_OUTPUT_VERIFICATION_AND_ACTUAL_RAW_RESTORE',path=str(parent_physical),compressed_bytes=parent_physical.stat().st_size,compressed_sha256=hashlib.file_digest(parent_physical.open('rb'),'sha256').hexdigest(),raw_sha256=R["input_raw_sha256"],durable_parent_complete_image=parent_image,durable_child_complete_image=descriptor,child_live_RAW_kernel_seals=15)
 Path('work/'+name+'_old_physical_cache_reclamation.json').write_text(json.dumps(retire,indent=2)+'\n');parent_physical.unlink()
 final=Path(prefix+'_matrix.bin.zst');temp=Path(str(final)+'.incomplete');snapshot=dict(status='SNAPSHOT_PENDING')
 try:
  assert not final.exists()and not temp.exists()
  os.lseek(childfd,0,os.SEEK_SET)
  with temp.open('xb')as output:
   p=subprocess.Popen(['zstd','-3','--long=27','--check','--single-thread','-c'],stdin=subprocess.PIPE,stdout=output)
   try:
    for block in iter(lambda:os.read(childfd,1048576),b''):
     if shutil.disk_usage(str(final.parent)).free<32*1024*1024:raise RuntimeError('snapshot free32MiB guard')
     p.stdin.write(block)
    p.stdin.close();assert p.wait()==0
   except BaseException:p.kill();p.wait();raise
  p=subprocess.Popen(['zstd','-d','-c',str(temp)],stdout=subprocess.PIPE);h=hashlib.sha256();n=0
  for block in iter(lambda:p.stdout.read(1048576),b''):h.update(block);n+=len(block)
  assert p.wait()==0 and h.hexdigest()==R['output_raw_sha256']and n==R['output_raw_bytes']
  os.replace(temp,final);snapshot=dict(status='PASS_COMPLETE_SNAPSHOT_ALL_RAW_SHA_AND_ZSTD_CHECKSUM',file=str(final),compressed_bytes=final.stat().st_size,compressed_sha256=hashlib.file_digest(final.open('rb'),'sha256').hexdigest(),raw_sha256=R['output_raw_sha256'],cache_compression_level=3)
 except Exception as error:
  snapshot=dict(status='PHYSICAL_SNAPSHOT_UNAVAILABLE_COMPLETE_SOURCE_IMAGE_AND_ALL_MATHEMATICAL_PROOFS_RETAINED',reason=str(error),durable_image=descriptor)
  if temp.exists():snapshot['partial_compressed_bytes']=temp.stat().st_size;temp.unlink()
 Path('work/'+name+'_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n')
 return final,snapshot
