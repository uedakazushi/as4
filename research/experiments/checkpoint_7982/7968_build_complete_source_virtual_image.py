from pathlib import Path
import struct,gzip,hashlib,json,importlib.util
spec=importlib.util.spec_from_file_location('trace_reader','work/7953_compile_discovery_traces_to_full_R_circuit.py')
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
def u32(n):return struct.pack('<I',n)
def text(s):
 b=s.encode();return u32(len(b))+b
def col(key,values):return u32(key)+u32(len(values))+b''.join(struct.pack('<Q',w)+s[8:]for w,s in sorted(values.items()))
def extract(path,expected):
 raw=gzip.open(path,'rb').read();assert hashlib.sha256(raw).hexdigest()==expected
 r=mod.Reader(raw);assert r.u32()==0x41533454;v=r.u32();ns,nt=r.u32(),r.u32();isha=r.text();keys=[r.u32()for _ in range(ns+nt)]
 frames=[]
 if v==27:
  assert r.u32()==3;pc,pr,nd=r.u32(),r.u64(),r.u32()
  for _ in range(nd):r.u32();r.item()
  pk,pivot=r.col();assert pk==pc;mu={}
  for _ in range(r.u32()):
   key,c=r.col();assert not c or list(c)==[pr]
   if c:mu[key]=c[pr]
  frames.append((pc,pr,pivot,mu));assert r.u32()==2**32-1
 else:
  assert v in [21,24];nf=r.u32()if v==24 else None
  while True:
   marker=r.u32()
   if marker==2**32-1:break
   assert marker==1 and r.u32()==len(frames);pc,pr=r.u32(),r.u64();pk,pivot=r.col();assert pk==pc;mu={}
   for _ in range(r.u32()):
    if v==21:key=r.u32();w,s=r.item();assert w==pr
    else:
     key,c=r.col();assert not c or list(c)==[pr]
     if not c:continue
     s=c[pr]
    mu[key]=s
   frames.append((pc,pr,pivot,mu))
  if nf is not None:assert len(frames)==nf
 assert r.u32()==len(frames);osha=r.text();assert r.u32()==ns-len(frames) and r.u32()==nt;r.text();assert r.p==len(raw)
 return keys,ns,nt,isha,osha,frames
def build(path,base,base_sha,logical_sha,keep,trace_specs):
 frames=[];initial=None;active=None;previous=None
 for trace,th in trace_specs:
  keys,ns,nt,isha,osha,ff=extract(trace,th)
  if initial is None:initial=keys;original_ns=ns;active=keys.copy()
  assert keys==active
  if previous is not None:assert isha==previous
  for pc,pr,pivot,mu in ff:active.remove(pc);frames.append((pc,pr,{w:s for w,s in pivot.items()if w in keep},mu))
  previous=osha
 b=struct.pack('<IIIII',0x41533449,32,21,original_ns,nt)+text(base)+text(base_sha)+text(logical_sha)
 b+=u32(len(keep))+b''.join(struct.pack('<Q',w)for w in sorted(keep))+b''.join(u32(k)for k in initial)+u32(len(frames))
 for pc,pr,pivot,mu in frames:
  b+=u32(pc)+struct.pack('<Q',pr)+col(pc,pivot)+u32(len(mu))
  for key,s in mu.items():b+=u32(key)+s
 b+=u32(2**32-1)+text('complete_source_and_target_image_not_target_only')
 Path(path).write_bytes(b)
 return dict(descriptor=path,descriptor_raw_sha256=hashlib.sha256(b).hexdigest(),base=base,base_raw_sha256=base_sha,logical_raw_sha256=logical_sha,sources=original_ns-len(frames),targets=nt,frames=len(frames),keep_rows=len(keep),trace_bindings=[dict(file=p,raw_sha256=h)for p,h in trace_specs])
if __name__=='__main__':
 c=json.load(open('work/7937_discovery_S21_branch_chain.json'));raw=Path(c['rowlist_file']).read_bytes();assert hashlib.sha256(raw).hexdigest()==c['rowlist_raw_sha256']
 assert struct.unpack('<II',raw[:8])==(0x41533443,30);n=struct.unpack('<I',raw[8:12])[0];keep=set(struct.unpack('<'+'Q'*n,raw[12:]));assert len(keep)==n
 specs=[(x['output_prefix']+'_trace.bin.gz',x['literal_trace_raw_sha256'])for x in c['cycles']]
 path='/tmp/as4-research/7968_complete_discovery_source_image.vinput'
 r=build(path,c['full_parent_prefix']+'_matrix.bin.gz',c['full_parent_raw_sha256'],c['active_raw_sha256'],keep,specs)
 r['status']='CANDIDATE_COMPLETE_SOURCE_VIRTUAL_IMAGE_FULL_CANONICAL_RAW_VERIFICATION_PENDING'
 Path('work/7968_complete_discovery_source_image.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
