from pathlib import Path
import struct,json,gzip,os,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();p=998244353;f=Path('work/3896_flat_D1_GF.bin').open('rb');magic,prime,ns,nt=struct.unpack('<IIII',f.read(16));assert prime==p and ns==6660 and nt==3
for _ in range(ns):
 key,nn=struct.unpack('<II',f.read(8))
 for j in range(nn):row,n=struct.unpack('<QI',f.read(12));f.seek(8*n,1)
end=f.tell();f.seek(16);sources=f.read(end-16);f.close();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));g=ctx.gens();D=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));shifts=[ctx.constant(1),*g[12:]];polys=[fmpq_mpoly(s,ctx)*sh for s in D['targets']for sh in shifts]
with Path('work/3900_flat_D1_combined_GF.bin').open('wb')as out:
 out.write(struct.pack('<IIII',magic,p,ns,12));out.write(sources)
 for j,poly in enumerate(polys,ns):
  dd=poly.to_dict();out.write(struct.pack('<II',j,len(dd)))
  for m,c in dd.items():
   assert all(e<16 for e in m);row=sum(int(e)<<(4*k)for k,e in enumerate(m));co=int(c.numerator)*pow(int(c.denominator),-1,p)%p;out.write(struct.pack('<QIII',row,1,0,co))
seq=[]
for name in ['3896_flat_D1_units','3898_flat_D1_continue']:
 lines=Path('work/'+name+'_pivots.txt').read_text().splitlines();pr,n=map(int,lines[0].split());assert pr==p and n==len(lines)-1;seq+=lines[1:]
assert len(seq)==6651;Path('work/3900_combined_replay_pivots.txt').write_text(str(p)+' '+str(len(seq))+'\n'+'\n'.join(seq)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';print('COMBINED_TARGETS_EXPORTED',len(polys),time.monotonic()-st,flush=True)
with Path('work/3900_combined_GF_replay.txt').open('w')as log:
 run=subprocess.run(['work/3532_global_polynomial_unit_parallel','work/3900_flat_D1_combined_GF.bin','work/3900_combined_GF','90','0','work/3900_combined_replay_pivots.txt'],env=env,stdout=log,stderr=subprocess.STDOUT,timeout=115)
print('COMBINED_GF_REPLAY_EXIT',run.returncode,time.monotonic()-st,flush=True)
