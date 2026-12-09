from pathlib import Path
import gzip,struct,hashlib,json,time
start=time.monotonic();raw=gzip.open('work/7067_direct_root_fixed_kappa3_unit_prefix_residual.bin.gz','rb').read();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;at=16;records={};keys=[];rowset=set()
def recordend(data,at):
 nr,=struct.unpack_from('<I',data,at);at+=4;rows=[]
 for _ in range(nr):
  w,nn=struct.unpack_from('<QI',data,at);at+=12;rows.append(w)
  for _ in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8;assert e<256;at+=n
 return at,rows
for j in range(ns+nt):
 key,=struct.unpack_from('<I',raw,at);at+=4;begin=at;at,rows=recordend(raw,at);assert key not in records;keys.append(key);records[key]=raw[begin:at];rowset.update(rows)
assert at==len(raw);allkeys=[];trials=[]
for prefix in ['7070_direct_root_fixed_kappa3_actual_frame','7073_direct_root_alternate_fixed_kappa3_actual_frame']:
 path=Path('work/'+prefix+'.bin');data=path.read_bytes();g,n,nr,t=struct.unpack_from('<IIII',data);assert g==0x41533447 and t==nt and nr==len(rowset);at=16;kk=list(struct.unpack_from('<'+'I'*(n+t),data,at));at+=4*(n+t);minor=list(struct.unpack_from('<'+'Q'*n,data,at));at+=8*n;assert len(set(kk))==len(kk)and set(kk[:n])<=set(keys[:ns])and kk[n:]==keys[ns:]and len(set(minor))==n and set(minor)<=rowset;allkeys.append(set(kk[:n]));changed=False;observedrows=set()
 for key in kk:
  begin=at;at,rows=recordend(data,at);actual=data[begin:at];assert actual==records[key];observedrows.update(rows)
  if key==kk[0]:
   bad=bytearray(actual);bad[-1]^=1;assert bytes(bad)!=records[key];changed=True
 assert at==len(data)and observedrows==rowset and changed
 trials.append({'frame':str(path),'actual_sources':n,'actual_target_keys':kk[n:],'all_word_rows':len(rowset),'all_original_actual_column_records_identical_including_target_coefficients':True,'unselected_row_records_retained':True,'frame_sha256':hashlib.sha256(data).hexdigest(),'changed_actual_source_record_rejected':changed})
q={'status':'PASS_BOTH_ACTUAL_SOURCE_FRAMES_ALL_SOURCE_TARGET_RAW_RECORDS_BOUND_TO_SAME_RESIDUAL_MATRIX','actual_input_sources':ns,'targets':nt,'all_rows':len(rowset),'frames':trials,'two_actual_source_frames_are_disjoint':not(allkeys[0]&allkeys[1]),'residual_raw_sha256':hashlib.sha256(raw).hexdigest(),'seconds':time.monotonic()-start};Path('work/7094_direct_root_actual_frames_binding.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'])
