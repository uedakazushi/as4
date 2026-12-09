from pathlib import Path
import gzip,struct,json,hashlib
prefix='/tmp/as4-research/7902_actual_three_source_candidate';p=json.load(open(prefix+'.json'));raw=gzip.open(prefix+'_literal_pivot.bin.gz','rb').read();assert hashlib.sha256(raw).hexdigest()==p['literal_pivot_raw_sha256'];at=0
def u32():
 global at
 x=struct.unpack_from('<I',raw,at)[0];at+=4;return x
def u64():
 global at
 x=struct.unpack_from('<Q',raw,at)[0];at+=8;return x
def text():
 global at
 n=u32();s=raw[at:at+n].decode();at+=n;return s
assert[u32()for _ in range(4)]==[0x41533456,21,0,1];assert u32()==439;n=u32();units=[]
for _ in range(n):
 word=u64();q=text();e=struct.unpack_from('<21q',raw,at);at+=168;nn=u32();terms=[(u32(),text())for _ in range(nn)]
 if terms==[(0,'1')]:units.append(dict(word=word,q=q,e=list(e)))
assert at==len(raw);out=dict(status='EXACT_LITERAL_SYNTHESIZED_SOURCE_KNOWN_UNIT_COMPONENTS_ONLY_NO_GAUSS',input_raw_sha256=p['input_raw_sha256'],literal_pivot_raw_sha256=p['literal_pivot_raw_sha256'],unit_rows=units);Path('work/7905_actual_synthesized_source_unit_rows.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
