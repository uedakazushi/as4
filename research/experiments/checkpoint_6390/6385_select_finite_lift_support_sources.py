from pathlib import Path
import struct,json,hashlib,time
st=time.monotonic();lines=Path('work/6327_k2_modular_lift/prime_1000000007.coefficients.txt').read_text().splitlines();ns,nt,power=map(int,lines[0].split());assert(ns,nt)==(848,3)and len(lines)==1+ns*nt
selected=[j for j in range(ns)if any(lines[1+t*ns+j]!='0'for t in range(nt))]
reports=[]
for label,parent in [('k2','work/6326_k2_primitive_univariate_source.bin'),('surface','work/6319_three_L_residual_source.bin')]:
 raw=Path(parent).read_bytes();magic,_,n,t=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and(n,t)==(ns,nt);pos=16;records=[];keys=[]
 for j in range(ns+nt):
  begin=pos;key,nr=struct.unpack_from('<II',raw,pos);pos+=8;keys.append(key)
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,pos);pos+=12
   for _ in range(nn):ex,nc=struct.unpack_from('<II',raw,pos);pos+=8+nc
  records.append(raw[begin:pos])
 assert pos==len(raw);path=Path('work/6385_'+label+'_selected_lift_support_sources.bin');path.write_bytes(struct.pack('<IIII',magic,0,len(selected),nt)+b''.join(records[j]for j in selected)+b''.join(records[ns:]))
 reports.append({'label':label,'parent':parent,'parent_sha256':hashlib.sha256(raw).hexdigest(),'output':str(path),'output_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bytes':path.stat().st_size,'selected_source_keys':[keys[j]for j in selected],'all_original_target_record_bytes_unchanged':True})
assert reports[0]['selected_source_keys']==reports[1]['selected_source_keys']
out={'status':'FINITE_LIFT_GUIDED_ACTUAL_SOURCE_SUBMODULE_SELECTION_ONLY_NOT_CHAR0_MEMBERSHIP_OR_SPAN_PROOF','finite_prime':1000000007,'finite_k':2,'selected_source_count':len(selected),'parent_source_count':ns,'selected_indices':selected,'reports':reports,'scope':'Every selected column is an actual vanishing source. A subset need not span the full module or yield the same identity at other k. Characteristic-zero target reduction must pass independently.','seconds':time.monotonic()-st};Path('work/6385_selected_lift_support_input.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k not in ['reports','selected_indices']},flush=True)
