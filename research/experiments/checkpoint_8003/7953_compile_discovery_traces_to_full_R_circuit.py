from pathlib import Path
import struct,gzip,json,hashlib
class Reader:
 def __init__(self,b):self.b=b;self.p=0
 def get(self,n):
  q=self.b[self.p:self.p+n];assert len(q)==n;self.p+=n;return q
 def u32(self):return struct.unpack('<I',self.get(4))[0]
 def u64(self):return struct.unpack('<Q',self.get(8))[0]
 def text(self):return self.get(self.u32()).decode()
 def item(self):
  p=self.p;word=self.u64();self.text();self.get(168)
  for _ in range(self.u32()):self.u32();self.text()
  return word,struct.pack('<Q',0)+self.b[p+8:self.p]
 def col(self):
  key=self.u32();a={}
  for _ in range(self.u32()):
   w,s=self.item();assert w not in a;a[w]=s
  return key,a
def text(s):
 b=s.encode();return struct.pack('<I',len(b))+b
def compile_chain(ledger,output):
 ch=json.loads(Path(ledger).read_text());allops=[];initial=None;expected=ch['projected_root_raw_sha256'];active=None;nt=None;bindings=[]
 for cycle in ch['cycles']:
  path=cycle.get('literal_trace_file',cycle['output_prefix']+'_trace.bin.gz');raw=gzip.open(path,'rb').read()
  h=hashlib.sha256(raw).hexdigest();assert h==cycle['literal_trace_raw_sha256']
  r=Reader(raw);magic=r.u32();version=r.u32()
  if magic==0x41533445:
   assert version==28 and initial is not None and r.u32()==21 and r.text()==expected==cycle['input_raw_sha256']
   count=r.u32()
   for _ in range(count):
    destination=r.u32();weights={}
    for _ in range(r.u32()):
     donor=r.u32();w,s=r.item();assert w==0 and donor not in weights;weights[donor]=s
    allops.append((1,destination,weights))
   assert r.u32()==2**32-1 and r.text()=='protected_source_donors_only' and r.p==len(raw)
   assert cycle['completed_steps']==0;expected=cycle['output_raw_sha256']
   bindings.append(dict(trace=path,raw_sha256=h,version=28,steps=0,source_destination_operations=count))
   continue
  assert magic==0x41533454 and version in [21,24,27]
  ns,ntr=r.u32(),r.u32();assert r.text()==expected==cycle['input_raw_sha256']
  keys=[r.u32()for _ in range(ns+ntr)];assert len(set(keys))==len(keys)
  if initial is None:initial=keys;nt=ntr;active=keys.copy()
  assert active==keys and nt==ntr
  count=0
  if version==27:
   assert r.u32()==3;pc=r.u32();pr=r.u64();nd=r.u32();donors={}
   for _ in range(nd):
    key=r.u32();w,s=r.item();assert w==0 and key not in donors;donors[key]=s
   allops.append((1,pc,donors));pk,pivot=r.col();assert pk==pc and pr in pivot
   weights={}
   for _ in range(r.u32()):
    key,col=r.col();assert not col or list(col)==[pr]
    if col:weights[key]=col[pr]
   allops.append((2,pc,weights));active.remove(pc);count=1;assert r.u32()==2**32-1
  else:
   frames=r.u32()if version==24 else None
   while True:
    marker=r.u32()
    if marker==2**32-1:break
    assert marker==1 and r.u32()==count;pc=r.u32();pr=r.u64();pk,pivot=r.col();assert pc==pk and pr in pivot
    weights={}
    for _ in range(r.u32()):
     if version==21:key=r.u32();w,s=r.item();assert w==pr
     else:
      key,col=r.col();assert not col or list(col)==[pr]
      if not col:continue
      s=col[pr]
     assert key not in weights;weights[key]=s
    allops.append((2,pc,weights));active.remove(pc);count+=1
   if frames is not None:assert count==frames
  assert r.u32()==count==cycle['completed_steps'];expected=r.text();assert expected==cycle['output_raw_sha256']
  assert r.u32()==len(active)-nt and r.u32()==nt
  stop=r.text();assert r.p==len(raw)
  bindings.append(dict(trace=path,raw_sha256=h,version=version,steps=count,stop=stop))
 assert expected==ch['active_raw_sha256']
 # Keep exactly the source dependency cone of the final targets.
 targets=set(initial[-nt:]);need=set();keep=[]
 for typ,key,weights in reversed(allops):
  if typ==2:
   chosen={j:v for j,v in weights.items()if j in targets or j in need}
   need.discard(key)
   if chosen:need.add(key);keep.append((typ,key,chosen))
  elif key in need:
   need.update(weights);keep.append((typ,key,weights))
 keep.reverse()
 ns=len(initial)-nt
 b=struct.pack('<IIIII',0x41533457,31,21,ns,nt)+text(ch['full_parent_raw_sha256'])
 b+=struct.pack('<'+'I'*len(initial),*initial)+struct.pack('<I',len(keep))
 for typ,key,weights in keep:
  b+=struct.pack('<III',typ,key,len(weights))
  for j,s in weights.items():b+=struct.pack('<I',j)+s
 b+=struct.pack('<I',2**32-1)+text('all_full_actual_targets_must_be_zero')
 Path(output).write_bytes(gzip.compress(b,mtime=0))
 report=dict(status='COMPILED_CANDIDATE_ONLY_FULL_NATIVE_ZERO_CHECK_REQUIRED',full_parent_raw_sha256=ch['full_parent_raw_sha256'],circuit_raw_sha256=hashlib.sha256(b).hexdigest(),circuit=output,full_parent=ch['full_parent_prefix']+'_matrix.bin.gz',source_operations_before_trimming=len(allops),source_operations_after_trimming=len(keep),needed_initial_sources=sorted(need),trace_bindings=bindings,actual_full_target_membership_proved=False)
 return report
if __name__=='__main__':
 r=compile_chain('work/7937_discovery_S21_branch_chain.json','/tmp/as4-research/7953_current_discovery_full_R_circuit.bin.gz')
 Path('work/7953_current_discovery_full_R_circuit.json').write_text(json.dumps(r,indent=2)+'\n')
 print(json.dumps(r))
