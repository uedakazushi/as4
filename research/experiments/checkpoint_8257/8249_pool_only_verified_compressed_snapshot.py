"""Copy an already fully verified/restored compressed child; preserve complete graphs."""
from pathlib import Path
import os,json,hashlib,subprocess,shutil,fcntl,time

def save_snapshot(parent_physical,parent_image,childfd,descriptor,R,identity,prefix,name,deadline=None):
 if deadline is None:deadline=time.monotonic()+300
 parent_physical=Path(parent_physical);assert parent_physical.resolve().is_relative_to(Path('work/8121_candidate_source_pool_cache').resolve()),'pool-only parent scope'
 assert parent_physical.suffix=='.zst'and parent_physical.is_file()
 d=json.load(open(descriptor));assert d['output_raw_sha256']==R['output_raw_sha256']and d['output_RAW_bytes']==R['output_raw_bytes']and d['parent_image']==parent_image
 V=json.load(open(d['actual_full_output_verification']));W=json.load(open(d['actual_deleted_compressed_output_restoration']));D=json.load(open(d['actual_compressed_child_deletion_receipt']))
 assert V['status'].startswith('PASS_')and W['status'].startswith('PASS_')and D['status'].startswith('ACTUAL_')
 assert V['output_raw_sha256']==W.get('output_raw_sha256',W.get('raw_sha256'))==D['raw_sha256']==R['output_raw_sha256']
 assert fcntl.fcntl(childfd,1034)==15 and os.fstat(childfd).st_size==identity['compressed_bytes']
 assert os.pread(childfd,4,0)==b'\x28\xb5\x2f\xfd'
 final=Path(prefix+'_matrix.bin.zst');temp=Path(str(final)+'.incomplete');assert not final.exists()and not temp.exists()
 if shutil.disk_usage(str(final.parent)).free+parent_physical.stat().st_size<identity['compressed_bytes']+32*1024**2:
  snapshot=dict(status='PHYSICAL_CACHE_NOT_COPIED_FREE_SPACE_PARENT_AND_COMPLETE_SOURCE_IMAGE_RETAINED',compressed_bytes=identity['compressed_bytes'],durable_image=descriptor,parent_physical=str(parent_physical))
 else:
  retire=dict(status='OLD_PHYSICAL_PARENT_RECLAIMED_ONLY_AFTER_ALL_FULL_OUTPUT_V_AND_ACTUAL_COMPRESSED_CHILD_DELETE_FRESH_W',path=str(parent_physical),compressed_bytes=parent_physical.stat().st_size,compressed_sha256=hashlib.file_digest(parent_physical.open('rb'),'sha256').hexdigest(),raw_sha256=R['input_raw_sha256'],durable_parent_complete_image=parent_image,durable_child_complete_image=descriptor,verified_child_compressed_sha256=identity['compressed_sha256'],kernel_seals=15)
  Path('work/'+name+'_old_physical_cache_reclamation.json').write_text(json.dumps(retire,indent=2)+'\n');parent_physical.unlink()
  try:
   os.lseek(childfd,0,os.SEEK_SET);h=hashlib.sha256()
   with temp.open('xb')as output:
    for block in iter(lambda:os.read(childfd,1048576),b''):
     if time.monotonic()>deadline:raise RuntimeError('compressed pool snapshot deadline')
     if shutil.disk_usage(str(final.parent)).free<32*1024**2:raise RuntimeError('compressed snapshot free32MiB guard')
     output.write(block);h.update(block)
   assert temp.stat().st_size==identity['compressed_bytes']and h.hexdigest()==identity['compressed_sha256']
   with open('work/'+name+'_snapshot_decode.txt','w')as log:
    subprocess.run(['work/8111_verify_compressed_full_RAW_logical4',str(temp),R['output_raw_sha256'],str(R['output_raw_bytes']),'work/'+name+'_snapshot_decode.json'],check=True,stdout=log,stderr=subprocess.STDOUT,timeout=min(300,max(.01,deadline-time.monotonic())))
   os.replace(temp,final);snapshot=dict(identity);snapshot.update(status='PASS_VERIFIED_COMPRESSED_COPY_FULL_PHYSICAL_SHA_AND_INDEPENDENT_STRICT_RAW_DECODE',file=str(final))
  except Exception as error:
   snapshot=dict(status='PHYSICAL_SNAPSHOT_UNAVAILABLE_ALL_MATH_PROOFS_COMPLETE_SOURCE_IMAGE_RETAINED',reason=str(error),durable_image=descriptor)
   if temp.exists():snapshot['partial_compressed_bytes']=temp.stat().st_size;temp.unlink()
 Path('work/'+name+'_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n');return final,snapshot
