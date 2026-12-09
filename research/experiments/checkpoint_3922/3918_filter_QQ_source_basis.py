from pathlib import Path
import struct,json
data=Path('work/3916_global_QQ_next_state.bin').read_bytes();off=0
def ui(n):
 global off
 z=int.from_bytes(data[off:off+n],'little');off+=n;return z
magic=ui(4);z=ui(4);ns=ui(4);nt=ui(4);assert magic==0x4153344B and nt==3;selected=set(json.loads(Path('work/3917_source_selection_with_extras.json').read_text())['selected_original_source_keys']);blocks=[];seen=set()
for j in range(ns+nt):
 start=off;key=ui(4);n=ui(4)
 for k in range(n):
  row=ui(8);nn=ui(4)
  for t in range(nn):mon=ui(4);length=ui(4);off+=length
 if j>=ns or key in selected:blocks.append(data[start:off]);seen.add(key)
assert off==len(data)and selected<=seen;Path('work/3918_QQ_selected_source_state.bin').write_bytes(struct.pack('<IIII',magic,0,len(selected),nt)+b''.join(blocks));print('QQ_FILTERED_EXACT_SOURCE_STATE',ns,len(selected))
