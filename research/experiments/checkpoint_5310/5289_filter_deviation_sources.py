from pathlib import Path
import struct,json,hashlib,time
st=time.monotonic();rec=json.load(open('work/5287_formIII_source_subset.json'));keep=set(rec['remaining_source_keys']);data=Path('work/5282_formIII_deviation_M5.bin').read_bytes();magic,rev,ns,nt=struct.unpack_from('<IIII',data,0);pos=16;columns=[];selected=[]
for j in range(ns+nt):
 start=pos;key,nrows=struct.unpack_from('<II',data,pos);pos+=8
 for _ in range(nrows):
  row,terms=struct.unpack_from('<QI',data,pos);pos+=12
  for __ in range(terms):
   exponent,size=struct.unpack_from('<II',data,pos);pos+=8+size
 if j>=ns or key in keep:columns.append(data[start:pos]);selected.append(key)
assert pos==len(data)and len(columns)==len(keep)+nt and set(selected[:-nt])==keep
out=Path('work/5289_deviation_source_subset.bin');out.write_bytes(struct.pack('<IIII',magic,rev,len(keep),nt)+b''.join(columns));report={'status':'SOURCE_SUBSET_ONLY_NO_SPANNING_ASSUMPTION','source_columns':len(keep),'target_columns':nt,'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/5289_deviation_source_subset.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
