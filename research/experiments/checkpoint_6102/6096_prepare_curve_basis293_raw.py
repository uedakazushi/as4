from pathlib import Path
import json,struct,hashlib
s=json.load(open('work/6095_original304_R67_wall_point_control.json'));assert s['alternate_basis_size']==293;data=Path(s['source_path']).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,304,494,2);keys=list(struct.unpack_from('<'+'I'*(n+nt),data,16));pos=16+4*(n+nt)+8*n;chosen=s['alternate_source_keys'];minor=s['alternate_monomial_rows'];wanted=set(chosen+keys[n:]);records={}
for key in keys:
 start=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4
 for _ in range(count):
  pos+=8;nn=struct.unpack_from('<I',data,pos)[0];pos+=4
  for _ in range(nn):
   _,length=struct.unpack_from('<II',data,pos);pos+=8+length
 if key in wanted:records[key]=data[start:pos]
assert pos==len(data)and len(records)==295
path=Path('work/6096_kplusone_basis293_raw.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',magic,293,494,2));f.write(struct.pack('<'+'I'*295,*(chosen+keys[n:])));f.write(struct.pack('<'+'Q'*293,*minor))
 for key in chosen+keys[n:]:f.write(records[key])
report={'status':'EXACT_SELECTED_ORIGINAL293_INVARIANT_COLUMNS_ALL494_ROWS_NOT_MEMBERSHIP_PROOF','selection_source':'work/6095_original304_R67_wall_point_control.json','source_sha256':hashlib.sha256(data).hexdigest(),'source_keys':chosen,'minor_rows':minor,'target_keys':keys[n:],'raw_matrix_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size};Path('work/6096_kplusone_basis293_raw.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['bytes'],flush=True)
