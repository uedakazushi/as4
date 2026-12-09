from pathlib import Path
import struct,json,sys,hashlib
mode=sys.argv[1]
if mode=='frame':
 src,selection,out=sys.argv[2:5];s=json.load(open(selection));chosen=s['selected_source_keys'];minor=s['minor_word_rows'];targets=s['target_keys'];n=len(chosen);assert len(set(chosen))==len(set(minor))==len(minor)==n
 raw=Path(src).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic in [0x4153344B,0x4153344D]and nt==len(targets);at=16;wanted=set(chosen);records={};rows=set();actualtargets=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,at);at+=8;take=key in wanted or j>=ns;record=bytearray(struct.pack('<I',nr))if take else None
  if j>=ns:actualtargets.append(key)
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,at);at+=12
   if take:record.extend(struct.pack('<QI',row,nn));rows.add(row)
   for _ in range(nn):
    if magic==0x4153344B:ex,nc=struct.unpack_from('<II',raw,at);at+=8;assert ex>>16==0;a,b=ex&255,ex>>8
    else:a,b,nc=struct.unpack_from('<III',raw,at);at+=12
    if take:assert b==0 and a<256;record.extend(struct.pack('<II',a,nc));record.extend(raw[at:at+nc])
    at+=nc
  if take:assert key not in records;records[key]=record
 assert at==len(raw)and actualtargets==targets and set(minor)<=rows and len(records)==n+nt
 with open(out+'.bin','wb')as f:
  f.write(struct.pack('<IIII',0x41533447,n,len(rows),nt));f.write(struct.pack('<'+'I'*(n+nt),*(chosen+targets)));f.write(struct.pack('<'+'Q'*n,*minor))
  for key in chosen+targets:f.write(records[key])
 r={'status':'EXACT_FIXED_ACTUAL_SOURCE_COLUMNS_AND_ALL_WORD_ROWS_EXPORTED_NO_FINITE_RANK_ASSUMPTION','source':src,'source_sha256':hashlib.sha256(raw).hexdigest(),'actual_source_count':n,'all_word_rows':len(rows),'target_keys':targets,'output_sha256':hashlib.sha256(Path(out+'.bin').read_bytes()).hexdigest()}
elif mode=='negative':
 src,out=sys.argv[2:4];raw=Path(src).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',raw);assert magic==0x41533447;at=16+4*(n+nt);minor=set(struct.unpack_from('<'+'Q'*n,raw,at));at+=8*n;change=None;source_end=None
 for j in range(n+nt):
  if j==n:source_end=at
  nn=struct.unpack_from('<I',raw,at)[0];at+=4
  for _ in range(nn):
   row,terms=struct.unpack_from('<QI',raw,at);begin=at;at+=12;dd={}
   for _ in range(terms):e,nc=struct.unpack_from('<II',raw,at);at+=8;dd[e]=int(raw[at:at+nc]);at+=nc
   if change is None and j==n and row not in minor:
    dd[0]=dd.get(0,0)+1;dd={e:c for e,c in dd.items()if c};replacement=bytearray(struct.pack('<QI',row,len(dd)))
    for e,c in sorted(dd.items(),reverse=True):s=str(c).encode();replacement.extend(struct.pack('<II',e,len(s)));replacement.extend(s)
    change=(begin,at,replacement,row)
 assert at==len(raw)and change is not None;begin,end,replacement,row=change;new=raw[:begin]+replacement+raw[end:];assert new[:source_end]==raw[:source_end];Path(out+'.bin').write_bytes(new)
 r={'status':'ACTUAL_EXISTING_NONMINOR_FIRST_TARGET_ROW_PLUS_ONE_INPUT_ALL_SOURCE_BYTES_IDENTICAL','row':row,'all_source_bytes_unchanged':True,'source_block_sha256':hashlib.sha256(raw[:source_end]).hexdigest(),'positive_sha256':hashlib.sha256(raw).hexdigest(),'negative_sha256':hashlib.sha256(new).hexdigest()}
else:raise AssertionError('MODE')
Path(out+'.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
