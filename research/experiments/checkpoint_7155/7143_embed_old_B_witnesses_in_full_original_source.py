from pathlib import Path
import struct,json,hashlib

def records(path):
 data=Path(path).read_bytes();magic,zero,ns,nt=struct.unpack_from('<IIII',data);assert(magic,zero)==(0x4153344B,0);at=16;out={}
 for _ in range(ns+nt):
  begin=at;key,nr=struct.unpack_from('<II',data,at);at+=8
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',data,at);at+=12
   for _ in range(nn):e,n=struct.unpack_from('<II',data,at);at+=8+n
  assert key not in out;out[key]=data[begin:at]
 assert at==len(data);return ns,nt,out,hashlib.sha256(data).hexdigest()
ns,nt,a,ah=records('work/6594_original_nine_flat_B_source.bin');full,nt2,b,bh=records('work/6602_original_nine_all495_Pf_flat_B_source.bin');assert(ns,nt,full,nt2)==(708,3,1203,3)and all(a[k]==b[k]for k in a);out=[]
for frame in [0,1]:
 p=Path(f'work/714{frame}_old_B_root_lift_frame{frame}_proposal.txt');r=json.load(open(f'work/714{frame}_old_B_root_lift_frame{frame}_report.json'));assert r['original_source_keys']==list(range(708))and r['target_keys']==[8000,8001,8002];lines=p.read_text().splitlines();assert len(lines)==708*3;dest=Path(f'work/7143_old_B_frame{frame}_embedded_full1203_proposal.txt')
 with dest.open('w')as f:
  for t in range(3):
   for line in lines[t*708:(t+1)*708]:f.write(line+'\n')
   for _ in range(495):f.write('(0)/(1);\n')
 out.append({'old_lift_proposal':str(p),'new_embedded_proposal':str(dest),'new_sha256':hashlib.file_digest(dest.open('rb'),'sha256').hexdigest(),'extra495_original_source_coefficients_zero':True})
r={'status':'EXACT_OLD708_SOURCE_AND_THREE_PB_TARGET_RECORDS_IDENTICAL_TO_SUBSET_OF_FULL1203_WITH_ZERO_EXTENSION_READY_NOT_MEMBERSHIP','old_original_raw_sha256':ah,'full_original_raw_sha256':bh,'all_old711_actual_source_target_records_byte_identical':True,'extra495_actual_source_keys':list(range(20000,20495)),'records':out};Path('work/7143_old_B_witness_full_original_embedding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
