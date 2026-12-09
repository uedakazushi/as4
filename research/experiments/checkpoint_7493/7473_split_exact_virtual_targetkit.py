from pathlib import Path
import gzip,struct,hashlib,json,subprocess,time
start=time.monotonic();src=Path('work/7462_actual_virtual_delta_squared_projection_targets.bin.gz');raw=gzip.open(src,'rb').read();at=0

def read(n):
 global at
 x=raw[at:at+n];assert len(x)==n;at+=n;return x

def u32():return struct.unpack('<I',read(4))[0]
def string():return read(u32())
assert(u32(),u32(),u32(),u32())==(0x41533456,15,0,3);records=[];chunks=[]
for _ in range(3):
 begin=at;key=u32();count=u32()
 for i in range(count):
  read(8);string();read(120)
  for j in range(u32()):read(4);string()
 chunk=raw[begin:at];chunks.append(chunk);part=struct.pack('<4I',0x41533456,15,1,0)+chunk;dst=Path('work/7473_exact_virtual_target_'+str(key)+'.bin.gz');dst.write_bytes(gzip.compress(part,compresslevel=6,mtime=0));assert gzip.open(dst,'rb').read()==part and dst.stat().st_size<20000000;records.append(dict(target_key=key,rows=count,file=str(dst),compressed_sha256=hashlib.file_digest(dst.open('rb'),'sha256').hexdigest(),compressed_bytes=dst.stat().st_size,raw_sha256=hashlib.sha256(part).hexdigest()))
assert at==len(raw);rebuilt=struct.pack('<4I',0x41533456,15,0,3)+b''.join(chunks);assert rebuilt==raw;temporaryraw=Path('work/7473_reassembled_targets_temporary.bin');temporarygz=Path('work/7473_reassembled_targets_temporary.bin.gz');temporaryraw.write_bytes(rebuilt)
with open('work/7473_reassembled_targets_gzip_copy.txt','w')as f:subprocess.run(['work/7422_native_gzip1_literal_copy',str(temporaryraw),str(temporarygz)],stdout=f,stderr=subprocess.STDOUT,check=True)
gzip_equal=temporarygz.read_bytes()==src.read_bytes();report=dict(status='PASS_THREE_ACTUAL_VIRTUAL_TARGET_LITERAL_SNAPSHOTS_FULL_RAW_AND_GZIP_BYTE_REASSEMBLY',original_frame=str(src),original_frame_raw_sha256=hashlib.sha256(raw).hexdigest(),original_frame_raw_bytes=len(raw),original_frame_compressed_sha256=hashlib.file_digest(src.open('rb'),'sha256').hexdigest(),original_frame_compressed_bytes=src.stat().st_size,targets=records,full_literal_RAW_reassembly_equal=True,reassembled_native_gzip1_bytes_also_equal=gzip_equal,recipe='Concatenate each decompressed single-target snapshot after its16-byte header, in listed target order; prepend <4I (0x41533456,15,0,3). Full RAW equals original7462targets. Native7422gzip1literalcopy recreates the measured compressed stream when equality flag true.',seconds=time.monotonic()-start,scope='Canonical verified virtual target kit, no new matrix transformation or classification claim.');Path('work/7473_actual_virtual_targetkit_binding.json').write_text(json.dumps(report,indent=2)+'\n');temporaryraw.unlink();temporarygz.unlink();print(report['status'],'gzip_equal',gzip_equal,[x['compressed_bytes']for x in records],report['seconds'],flush=True)
