from pathlib import Path
import struct,time,json
st=time.monotonic();raw=memoryview(Path('work/3818_axis_M5_QQ.bin').read_bytes());pos=0
def get(fmt):
 global pos
 q=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return q
magic,_,ns,nt=get('<IIII');assert magic==0x41533451;p=998244353;target=Path('work/3823_axis_M5_GF998244353.bin')
with target.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153344D,p,ns,nt))
 for _ in range(ns+nt):
  key,count=get('<II');out.write(struct.pack('<II',key,count))
  for _ in range(count):
   row,n=get('<QI');terms=[]
   for _ in range(n):
    exp,a,b=get('<IqQ');co=a*pow(b,-1,p)%p
    if co:terms.append((exp,co))
   assert terms;out.write(struct.pack('<QI',row,len(terms)))
   for e,c in terms:out.write(struct.pack('<II',e,c))
assert pos==len(raw);print('FFT_PRIME_INPUT_EXPORTED',p,ns,nt,target.stat().st_size,time.monotonic()-st,flush=True)
