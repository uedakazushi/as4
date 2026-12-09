from pathlib import Path
import json,gzip,struct,time,subprocess,os
from flint import fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));g=ctx.gens();source=[fmpq_mpoly(s,ctx)for s in D['source']];targets=[fmpq_mpoly(s,ctx)for s in D['targets']];prime=998244353;env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu'
for degree in[0,1]:
 shifts=[ctx.constant(1)]+(list(g[12:])if degree else[]);ns=len(source)*len(shifts)
 for exact in[False,True]:
  path=Path('work/3896_flat_D'+str(degree)+'_'+('QQ'if exact else'GF')+'.bin')
  with path.open('wb')as f:
   f.write(struct.pack('<IIII',0x41533451 if exact else 0x4153344D,0 if exact else prime,ns,3))
   polys=(a*b for a in source for b in shifts)
   import itertools
   for key,p in enumerate(itertools.chain(polys,targets)):
    dd=p.to_dict();f.write(struct.pack('<II',key,len(dd)))
    for m,c in dd.items():
     assert all(0<=e<16 for e in m);row=sum(int(e)<<(4*j)for j,e in enumerate(m));f.write(struct.pack('<QI',row,1));a,b=int(c.numerator),int(c.denominator);f.write(struct.pack('<IqQ',0,a,b)if exact else struct.pack('<II',0,a*pow(b,-1,prime)%prime))
  print('EXPORTED_FLAT_BOUNDED',degree,exact,path.stat().st_size,time.monotonic()-st,flush=True)
 prefix='work/3896_flat_D'+str(degree)+'_units'
 with Path(prefix+'.txt').open('w')as log:
  try:run=subprocess.run(['work/3532_global_polynomial_unit_parallel','work/3896_flat_D'+str(degree)+'_GF.bin',prefix,'45'],env=env,stdout=log,stderr=subprocess.STDOUT,timeout=80);status=run.returncode
  except subprocess.TimeoutExpired:status='TIMEOUT'
 print('BOUNDED_CONSTANT_SPAN_DISCOVERY',degree,'status',status,time.monotonic()-st,flush=True)
