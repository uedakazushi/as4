from pathlib import Path
import gzip,struct,hashlib,json

def decode_trace(path):
 raw=gzip.open(path,'rb').read();at=0
 def rd(n):
  nonlocal at
  v=raw[at:at+n];assert len(v)==n;at+=n;return v
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def poly():return [u64()for _ in range(u32())]
 def vec():return {'node':u32(),'values':[poly()for _ in range(m)]}
 assert(u32(),u32())==(0x41533455,3);p=u64();k=struct.unpack('<q',rd(8))[0];m,ns,nt=u32(),u32(),u32();inputsha=rd(u32()).decode();words=[u64()for _ in range(m)];sf=[[u64(),u64()]for _ in range(6)];cols=[{'key':u32(),'scale':list(struct.unpack('<6q',rd(48)))}for _ in range(ns+nt)];basis=[vec()for _ in range(m)];targets=[vec()for _ in range(nt)];n=u32();nodes=[struct.unpack('<IIIIQ',rd(24))for _ in range(n)];assert at==len(raw)
 for i,(t,a,b,d,c)in enumerate(nodes):
  assert t<=5
  if t in(3,4,5):assert a<i
  if t==3:assert b<i
  if t==5:assert d<6
 return dict(prime=p,kappa=k,rows=m,sources=ns,targets=nt,matrix_raw_sha256=inputsha,word_rows=words,known_linear_factors=sf,columns=cols,basis=basis,target_normalforms=targets,nodes=nodes,raw_sha256=hashlib.sha256(raw).hexdigest(),raw_bytes=len(raw))
if __name__=='__main__':
 path='/tmp/as4-research/7670_actual_fixed_kappa5_GF_module_p1000000007_trace.bin.gz';r=decode_trace(path);counts=[];maxdiv=[]
 for target in r['target_normalforms']:
  seen=set();stack=[target['node']]
  while stack:
   i=stack.pop()
   if i in seen:continue
   seen.add(i);t,a,b,d,c=r['nodes'][i]
   if t in(3,4,5):stack.append(a)
   if t==3:stack.append(b)
  depth={}
  for i in sorted(seen):
   t,a,b,d,c=r['nodes'][i];v=[0]*6
   if t in(3,4,5):v=depth[a].copy()
   if t==3:v=[max(x,y)for x,y in zip(v,depth[b])]
   if t==5:v[d]+=1
   depth[i]=v
  counts.append(len(seen));maxdiv.append(depth[target['node']])
 report={k:v for k,v in r.items()if k not in ['nodes','basis','target_normalforms']};report.update(status='PASS_ACTUAL_GF_OPERATION_TRACE_STRUCTURE_ONLY',operation_nodes=len(r['nodes']),target_reachable_nodes=counts,target_SF_denominator_path_bounds=maxdiv,target_normalforms_zero=[not any(v['values'])for v in r['target_normalforms']],scope='Trace structural audit only; does not independently establish source identities or characteristic-zero membership.')
 Path('work/7671_actual_GF_trace_structure_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(counts,maxdiv,flush=True)
