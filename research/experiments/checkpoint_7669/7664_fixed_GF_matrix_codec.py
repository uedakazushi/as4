from pathlib import Path
import gzip,struct,hashlib

def decode_fixed_GF_matrix(path):
 raw=gzip.open(path,'rb').read();at=0
 def read(n):
  nonlocal at
  v=raw[at:at+n];assert len(v)==n;at+=n;return v
 def u32():return struct.unpack('<I',read(4))[0]
 def u64():return struct.unpack('<Q',read(8))[0]
 def s64():return struct.unpack('<q',read(8))[0]
 assert(u32(),u32())==(0x41533455,2);p=u64();kappa=s64();nr,ns,nt=u32(),u32(),u32();words=[u64()for _ in range(nr)];sf=[[u64(),u64()]for _ in range(6)];columns=[]
 for j in range(ns+nt):
  key=u32();scale=[s64()for _ in range(6)];values=[]
  for _ in range(nr):values.append([u64()for _ in range(u32())])
  assert all(all(0<=c<p for c in F)for F in values);columns.append(dict(key=key,role='source'if j<ns else'target',known_unit_scale_exponents=scale,polynomial_coefficients=values))
 assert at==len(raw)and len(set(words))==nr and len({c['key']for c in columns})==ns+nt
 return dict(prime=p,kappa=kappa,rows=nr,sources=ns,targets=nt,word_rows=words,known_linear_factors=sf,columns=columns,raw_sha256=hashlib.sha256(raw).hexdigest(),raw_bytes=len(raw))
