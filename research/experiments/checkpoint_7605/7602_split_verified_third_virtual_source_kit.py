from pathlib import Path
import gzip,struct,hashlib,json,subprocess,time
start=time.monotonic();D=json.load(open('work/7597_independent_actual_third_virtual_source_certificate.json'));src=Path(D['third_virtual_source']);raw=gzip.open(src,'rb').read();assert hashlib.sha256(raw).hexdigest()==D['third_virtual_source_raw_sha256'];at=0

def read(n):
 global at
 a=raw[at:at+n];assert len(a)==n;at+=n;return a

def u32():return struct.unpack('<I',read(4))[0]
def string():return read(u32())
assert(u32(),u32(),u32(),u32())==(0x41533456,15,1,0);key=u32();count=u32();assert(key,count)==(4000000000,230);chunks=[]
for j in range(count):
 begin=at;read(8);string();read(120)
 for _ in range(u32()):read(4);string()
 chunks.append(raw[begin:at])
assert at==len(raw);records=[]
for j,begin in enumerate(range(0,count,80)):
 piece=chunks[begin:begin+80];part=struct.pack('<6I',0x41533456,15,1,0,key,len(piece))+b''.join(piece);p=Path(f'work/7602_third_virtual_source_row_piece_{j}.bin.gz');p.write_bytes(gzip.compress(part,compresslevel=6,mtime=0));assert p.stat().st_size<20000000;records.append(dict(file=str(p),first_row_index=begin,rows=len(piece),raw_sha256=hashlib.sha256(part).hexdigest(),compressed_sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),compressed_bytes=p.stat().st_size))
rebuilt=struct.pack('<6I',0x41533456,15,1,0,key,count)+b''.join(gzip.open(r['file'],'rb').read()[24:]for r in records);assert rebuilt==raw;tmp=Path('/tmp/as4-research/7602_reassembled_B3_raw.bin');out=Path(str(tmp)+'.gz');tmp.write_bytes(rebuilt)
with open('work/7602_reassembled_B3_gzip_copy.txt','w')as f:subprocess.run(['work/7422_native_gzip1_literal_copy',str(tmp),str(out)],stdout=f,stderr=subprocess.STDOUT,check=True)
assert out.read_bytes()==src.read_bytes();result=dict(status='PASS_THIRD_VIRTUAL_SOURCE_THREE_LITERAL_ROW_PIECES_FULL_RAW_AND_NATIVE_GZIP1_BYTE_REASSEMBLY',original_source=str(src),original_raw_sha256=hashlib.sha256(raw).hexdigest(),original_raw_bytes=len(raw),original_compressed_sha256=hashlib.file_digest(src.open('rb'),'sha256').hexdigest(),original_compressed_bytes=src.stat().st_size,pieces=records,recipe='Decompress each piece, remove24-byte <6I header, concatenate row payloads in listed order; prepend <6I (0x41533456,15,1,0,4000000000,230). Entire RAW and native gzip1 byte equality verified.',seconds=time.monotonic()-start);Path('work/7602_third_virtual_source_literal_row_kit_binding.json').write_text(json.dumps(result,indent=2)+'\n');tmp.unlink();out.unlink();print(result['status'],[r['compressed_bytes']for r in records],result['seconds'],flush=True)
