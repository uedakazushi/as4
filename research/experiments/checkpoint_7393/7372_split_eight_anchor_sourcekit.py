from pathlib import Path
import gzip,struct,hashlib,json,time
start=time.monotonic();src=Path('work/7330_actual_eight_full_source_frame.bin.gz');raw=gzip.open(src,'rb').read();at=0

def read(n):
 global at
 a=raw[at:at+n];assert len(a)==n;at+=n;return a

def u32():return struct.unpack('<I',read(4))[0]
def text():return read(u32())
assert(u32(),u32(),u32(),u32())==(0x41533456,15,8,0)
records=[];chunks=[]
for j in range(8):
 begin=at;key=u32();count=u32()
 for i in range(count):
  read(8);text();read(15*8)
  for z in range(u32()):read(4);text()
 chunk=raw[begin:at];chunks.append(chunk);snapshot=struct.pack('<4I',0x41533456,15,1,0)+chunk;dst=Path('work/7372_exact_anchor_source_'+str(key)+'.bin.gz');dst.write_bytes(gzip.compress(snapshot,compresslevel=6,mtime=0));assert gzip.open(dst,'rb').read()==snapshot
 records.append(dict(source=key,rows=count,cache=str(dst),compressed_bytes=dst.stat().st_size,compressed_sha256=hashlib.file_digest(dst.open('rb'),'sha256').hexdigest(),raw_sha256=hashlib.sha256(snapshot).hexdigest()));assert dst.stat().st_size<20000000
assert at==len(raw);rebuilt=struct.pack('<4I',0x41533456,15,8,0)+b''.join(chunks);assert rebuilt==raw
r=dict(status='PASS_LITERAL_EIGHT_SOURCE_SPLIT_AND_FULL_RAW_BYTE_REASSEMBLY',input=str(src),input_compressed_sha256=hashlib.file_digest(src.open('rb'),'sha256').hexdigest(),input_compressed_bytes=src.stat().st_size,input_raw_sha256=hashlib.sha256(raw).hexdigest(),input_raw_bytes=len(raw),sources=records,reassembly_recipe='Concatenate each decompressed single-source snapshot after its 16-byte header in listed source order; prepend original <4I header (0x41533456,15,8,0). Full RAW bytes and SHA agree exactly with original 7330 eight-anchor frame. Source and polynomial bytes are copied literally, not transformed.',parent_binding='work/7330_actual_eight_full_source_frame.json',seconds=time.monotonic()-start,scope='Reproducibility source kit for exact coefficient constraints; no new row identity or classification claim.');Path('work/7372_eight_anchor_sourcekit_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],[x['compressed_bytes']for x in records],r['seconds'],flush=True)
