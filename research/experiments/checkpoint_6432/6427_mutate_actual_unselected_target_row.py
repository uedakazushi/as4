from pathlib import Path
import struct,json,hashlib
raw=Path('work/6421_small_univariate_frame.bin').read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',raw);assert magic==0x41533447
at=16+4*(n+nt);minor=set(struct.unpack_from('<'+'Q'*n,raw,at));at+=8*n;source_end=None;change=None
for j in range(n+nt):
 if j==n:source_end=at
 nn=struct.unpack_from('<I',raw,at)[0];at+=4
 for _ in range(nn):
  row,terms=struct.unpack_from('<QI',raw,at);rowat=at;at+=12;poly=[]
  for _ in range(terms):
   exp,l=struct.unpack_from('<II',raw,at);at+=8;s=raw[at:at+l];at+=l;poly.append((exp,int(s)))
  if change is None and j==n and row not in minor:
   dd=dict(poly);dd[0]=dd.get(0,0)+1;dd={e:c for e,c in dd.items()if c};new=struct.pack('<QI',row,len(dd))
   for e,c in sorted(dd.items(),reverse=True):s=str(c).encode();new+=struct.pack('<II',e,len(s))+s
   change=(rowat,at,new,row)
assert at==len(raw)and change is not None;a,b,new,row=change;mut=raw[:a]+new+raw[b:];assert raw[:source_end]==mut[:source_end]
out='work/6427_actual_unselected_target_row_plus_one.bin';Path(out).write_bytes(mut)
report={'status':'ACTUAL_EXISTING_TARGET_WORD_ROW_OUTSIDE_MINOR_PLUS_ONE_NEGATIVE_INPUT_PREPARED','row':row,'minor_excludes_mutated_row':row not in minor,'all_source_column_bytes_unchanged':True,'source_block_sha256':hashlib.sha256(raw[:source_end]).hexdigest(),'positive_sha256':hashlib.sha256(raw).hexdigest(),'negative_sha256':hashlib.sha256(mut).hexdigest(),'output':out};Path('work/6427_actual_negative_input.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
