from pathlib import Path
import struct,json,hashlib,time,sys,collections
started=time.monotonic();inputpath,outputprefix=sys.argv[1:3];raw=Path(inputpath).read_bytes();magic,version,ns,nt=struct.unpack_from('<IIII',raw);assert magic in [0x4153344B,0x4153344D];pos=16;sources=[];targets=[];profiles=[]
for j in range(ns+nt):
 begin=pos;key,nr=struct.unpack_from('<II',raw,pos);pos+=8;terms=0;maxk=maxt=-1
 for _ in range(nr):
  word,n=struct.unpack_from('<QI',raw,pos);pos+=12;terms+=n
  for _ in range(n):
   if magic==0x4153344B:
    ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;assert ex>>16==0;a,b=ex&255,ex>>8
   else:a,b,nc=struct.unpack_from('<III',raw,pos);pos+=12
   maxk=max(maxk,a);maxt=max(maxt,b);pos+=nc
 record=raw[begin:pos]
 if j<ns:sources.append(((maxt,terms,nr,maxk,key),record));profiles.append({'key':key,'tau_degree':maxt,'terms':terms,'rows':nr,'k_degree':maxk})
 else:targets.append(record)
assert pos==len(raw);sources.sort(key=lambda x:x[0]);path=Path(outputprefix+'.bin');path.write_bytes(raw[:16]+b''.join(r for _,r in sources)+b''.join(targets))
assert len({struct.unpack_from('<I',r)[0]for _,r in sources})==ns
report={'status':'PASS_EXACT_COLUMN_REORDERING_ONLY_ALL_SOURCE_AND_TARGET_RECORDS_BYTE_PRESERVED','input':inputpath,'source_count':ns,'target_count':nt,'input_sha256':hashlib.sha256(raw).hexdigest(),'output_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'source_sort_key':['max_tau_degree','parameter_term_count','word_row_count','max_k_degree','source_key'],'tau_degree_counts':dict(sorted(collections.Counter(p['tau_degree']for p in profiles).items())),'first_25_sorted_keys':[score[-1]for score,r in sources[:25]],'target_records_sha256':hashlib.sha256(b''.join(targets)).hexdigest(),'seconds':time.monotonic()-started};Path(outputprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
