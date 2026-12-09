"""Exact canonical byte delta for replacing an empty source by a literal pivot."""
from pathlib import Path
import gzip,hashlib,struct

def measure(preview,input_bytes,source_key,raw_limit=2*1024**3-1):
 assert preview['source_A_terms_before']==0 and preview['source_a']==source_key
 raw=gzip.open(preview['literal_pivot_file']if 'literal_pivot_file'in preview else preview['_prefix']+'_literal_pivot.bin.gz','rb').read()
 assert 24<=len(raw)<=128*1024**2 and hashlib.sha256(raw).hexdigest()==preview['literal_pivot_raw_sha256']
 assert struct.unpack('<IIII',raw[:16])==(0x41533456,21,0,1)
 p=16
 def take(n):
  nonlocal p
  b=raw[p:p+n];assert len(b)==n;p+=n;return b
 def u32():return struct.unpack('<I',take(4))[0]
 def text():return take(u32())
 assert u32()==source_key;rows=u32();terms=0;words=[]
 for _ in range(rows):
  words.append(struct.unpack('<Q',take(8))[0]);text();take(168);n=u32();terms+=n
  for _ in range(n):u32();text()
 assert p==len(raw)and len(words)==len(set(words))and preview['pivot_word']in words and terms==preview['constructed_source_terms']and rows==preview['constructed_source_rows']
 predicted=input_bytes+len(raw)-24
 assert predicted<=raw_limit
 return dict(predicted_output_RAW_bytes=predicted,literal_RAW_bytes=len(raw),delta_RAW_bytes=len(raw)-24,NN_added=terms,rows_added=rows,empty_source_canonical_bytes=8,literal_header_bytes=16)
