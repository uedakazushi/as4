from pathlib import Path
import struct,hashlib,json,time
start=time.monotonic();source=Path('work/6319_three_L_residual_source.bin');data=source.read_bytes();magic,zero,ns,nt=struct.unpack_from('<IIII',data);assert(magic,zero,ns,nt)==(0x4153344B,0,848,3);assert hashlib.sha256(data).hexdigest()==json.load(open('work/6702_fresh_global_original_L_residual_binding.json'))['PL_residual_binary_sha256'];at=16;keys=[];records=[];rows=set();three=[3**i for i in range(256)];actualentries=0
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,at);at+=8;keys.append(key);col={}
 for _ in range(nr):
  w,nn=struct.unpack_from('<QI',data,at);at+=12;p={}
  for _ in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8;c=int(data[at:at+n]);at+=n;assert e<65536;a=e&255;b=e>>8;p[b]=p.get(b,0)+c*three[a]
  p={e:c for e,c in p.items()if c}
  if p:col[w]=p;rows.add(w);actualentries+=1
 rec=bytearray(struct.pack('<I',len(col)))
 for w,p in sorted(col.items()):
  rec+=struct.pack('<QI',w,len(p))
  for e,c in sorted(p.items(),reverse=True):b=str(c).encode();rec+=struct.pack('<II',e,len(b))+b
 records.append(rec)
assert at==len(data);out=Path('work/7090_original_root_unscaled_fixed_kappa3_allrows.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344C,ns,len(rows),nt));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<I',0))
 for r in records:f.write(r)
q={'status':'ACTUAL_ORIGINAL_ROOT_ALL848_SOURCES_THREE_PL_TARGETS_KAPPA3_UNSCALED_UNIVARIATE_INTEGER_MATRIX_READY_NOT_MEMBERSHIP','source_sha256':hashlib.sha256(data).hexdigest(),'output_sha256':hashlib.file_digest(out.open('rb'),'sha256').hexdigest(),'sources':ns,'targets':nt,'all_word_rows':len(rows),'actual_nonzero_entry_records':actualentries,'unknown_or_known_parameter_content_removed':False,'any_column_rescaled':False,'original_kappa':3,'serialized_k_equals_original_tau':True,'seconds':time.monotonic()-start};Path('work/7090_original_root_unscaled_fixed_kappa3_allrows.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
