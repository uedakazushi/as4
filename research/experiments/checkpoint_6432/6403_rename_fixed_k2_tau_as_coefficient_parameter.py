from pathlib import Path
import struct,json,hashlib,time,sys
st=time.monotonic();source,outprefix=sys.argv[1:3];inverse=len(sys.argv)>3 and sys.argv[3]=='inverse';raw=Path(source).read_bytes();out=bytearray(raw);magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic in [0x4153344B,0x4153344D];pos=16;terms=0
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',raw,pos);pos+=12
  for _ in range(nn):
   if magic==0x4153344B:
    ex,nc=struct.unpack_from('<II',raw,pos);assert ex>>16==0;a,b=ex&255,ex>>8
    assert(b==0 if inverse else a==0),'INPUT_MUST_HAVE_ONLY_ORIGINAL_TAU_OR_RENAMED_K'
    struct.pack_into('<I',out,pos,b|(a<<8));pos+=8
   else:
    a,b,nc=struct.unpack_from('<III',raw,pos);assert(b==0 if inverse else a==0),'INPUT_MUST_HAVE_ONLY_ONE_PARAMETER'
    struct.pack_into('<II',out,pos,b,a);pos+=12
   pos+=nc;terms+=1
assert pos==len(raw);path=Path(outprefix+'.bin');path.write_bytes(out)
report={'status':'EXACT_VARIABLE_RENAMING_ONLY_ALL_COEFFICIENT_TEXT_AND_WORD_RECORDS_UNCHANGED','input':source,'output':str(path),'input_sha256':hashlib.sha256(raw).hexdigest(),'output_sha256':hashlib.sha256(out).hexdigest(),'sources':ns,'targets':nt,'terms':terms,'inverse':inverse,'map':'old original_tau -> serialized k; serialized tau is unused'if not inverse else'serialized k -> original_tau','scope':'Fixed original parameter k=2. Ring isomorphism only. New k-field poles are original tau poles and MUST be recorded/covered.','seconds':time.monotonic()-st};Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
