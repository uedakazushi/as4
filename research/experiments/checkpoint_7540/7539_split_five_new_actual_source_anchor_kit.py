from pathlib import Path
import gzip,struct,hashlib,json,subprocess,time
start=time.monotonic();src=Path('/tmp/as4-research/7535_five_new_full_source_anchors.bin.gz');raw=gzip.open(src,'rb').read();at=0

def read(n):
 global at
 x=raw[at:at+n];assert len(x)==n;at+=n;return x

def u32():return struct.unpack('<I',read(4))[0]
def string():return read(u32())
assert(u32(),u32(),u32(),u32())==(0x41533456,15,5,0);records=[];chunks=[]
for _ in range(5):
 begin=at;key=u32();count=u32()
 for i in range(count):
  read(8);string();read(120)
  for j in range(u32()):read(4);string()
 chunk=raw[begin:at];chunks.append(chunk);part=struct.pack('<4I',0x41533456,15,1,0)+chunk;dst=Path('work/7539_exact_new_anchor_source_'+str(key)+'.bin.gz');dst.write_bytes(gzip.compress(part,compresslevel=6,mtime=0));assert gzip.open(dst,'rb').read()==part and dst.stat().st_size<20000000;records.append(dict(source_key=key,rows=count,file=str(dst),compressed_sha256=hashlib.file_digest(dst.open('rb'),'sha256').hexdigest(),compressed_bytes=dst.stat().st_size,raw_sha256=hashlib.sha256(part).hexdigest()))
assert at==len(raw);rebuilt=struct.pack('<4I',0x41533456,15,5,0)+b''.join(chunks);assert rebuilt==raw;temporaryraw=Path('/tmp/as4-research/7539_reassembled_frame_temporary.bin');temporarygz=Path('/tmp/as4-research/7539_reassembled_frame_temporary.bin.gz');temporaryraw.write_bytes(rebuilt)
with open('work/7539_reassembled_frame_gzip_copy.txt','w')as f:subprocess.run(['work/7422_native_gzip1_literal_copy',str(temporaryraw),str(temporarygz)],stdout=f,stderr=subprocess.STDOUT,check=True)
gzip_equal=temporarygz.read_bytes()==src.read_bytes();report=dict(status='PASS_FIVE_NEW_ACTUAL_SOURCE_ANCHOR_LITERAL_SNAPSHOTS_FULL_FRAME_RAW_BYTE_REASSEMBLY',original_frame=str(src),original_frame_raw_sha256=hashlib.sha256(raw).hexdigest(),original_frame_raw_bytes=len(raw),original_frame_compressed_sha256=hashlib.file_digest(src.open('rb'),'sha256').hexdigest(),original_frame_compressed_bytes=src.stat().st_size,sources=records,full_literal_RAW_reassembly_equal=True,reassembled_native_gzip1_bytes_also_equal=gzip_equal,recipe='Concatenate each decompressed single-source snapshot after its16-byte header, in listed source order; prepend <4I (0x41533456,15,5,0). Full RAW equals original7535frame. Native7422gzip1literalcopy recreates the measured compressed stream when equality flag true.',seconds=time.monotonic()-start,scope='Canonical verification source kit, no new matrix transformation or classification claim.');Path('work/7539_five_new_anchor_sourcekit_binding.json').write_text(json.dumps(report,indent=2)+'\n');temporaryraw.unlink();temporarygz.unlink();print(report['status'],'gzip_equal',gzip_equal,[x['compressed_bytes']for x in records],report['seconds'],flush=True)
