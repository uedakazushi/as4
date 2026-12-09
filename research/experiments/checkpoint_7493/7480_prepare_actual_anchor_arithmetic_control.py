from pathlib import Path
from fractions import Fraction
import json,gzip,struct,hashlib,subprocess
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);words=set(map(int,Path('work/7445_current261_word_rows.txt').read_text().split()[1:]));raw=bytearray(struct.pack('<4I',0x41533456,15,3,0))
def u32(n):raw.extend(struct.pack('<I',n))
def text32(x):b=str(x).encode();u32(len(b));raw.extend(b)
for key in [211,216,232]:
 C={w:v for w,v in decode(f'work/7372_exact_anchor_source_{key}.bin.gz')[key].items()if w in words};u32(key);u32(len(C))
 for w,(q,e,f)in sorted(C.items()):
  raw.extend(struct.pack('<Q',w));text32(q);raw.extend(struct.pack('<15q',*e));terms=sorted(f.to_dict().items(),reverse=True);u32(len(terms))
  for (x,y),c in terms:u32(int(x)+(int(y)<<8));text32(c)
path='work/7480_actual_three_anchor_physical261.bin.gz';Path(path).write_bytes(gzip.compress(raw,compresslevel=6,mtime=0));sha=hashlib.sha256(raw).hexdigest();M=json.load(open('work/7462_actual_virtual_delta_squared_projection_verified_virtual_matrix.json'))
with open('work/7480_native_three_anchor_projection.txt','w')as f:subprocess.run(['work/7449_stream_redundant_known_unit_source_projection',path,M['virtual_source_file'],str(M['pivot_row']),'work/7480_actual_three_anchor_projection',sha,M['virtual_source_raw_sha256']],check=True,stdout=f,stderr=subprocess.STDOUT)
Path('work/7480_actual_three_anchor_arithmetic_control_setup.json').write_text(json.dumps(dict(status='NATIVE_SELECTED_ANCHOR_ARITHMETIC_COMPLETE_PYTHON_COMPARISON_PENDING',input_raw_sha256=sha,source_keys=[211,216,232],scope='Arithmetic cross-check only; B is not asserted to belong to this three-column submodule.'),indent=2)+'\n')
