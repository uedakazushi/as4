from pathlib import Path
import struct,gzip,hashlib,json,subprocess,sympy as S,copy
source=Path('work/7792_S21_Gaussian_independent_controls_and_actual.py').read_text();exec(source[:source.index('C={10:')])
C={5:{1:k*t},10:{16:2*(k+2),256:k+7,4096:t+7,65536:k*t+1},20:{256:3*(2*k+1),4096:k+t+7,65536:t-7},30:{4096:5*(k+5),65536:k-7},40:{65536:7*(5*k+1)}}
words=[16,256,4096,65536]
def combo(weights):return {w:S.expand(sum(f*C[key].get(w,0)for key,f in weights.items()))for w in words}
C[50]=combo({10:k,20:t,40:k-1});C[60]=combo({10:t,30:k+7,40:2});C[6000]=combo({10:t-2,20:k-5,30:k*t,40:1});C[6001]=combo({10:k,20:2*t,30:k-3,40:t+7});raw=bytearray(struct.pack('<IIII',0x4153344B,0,7,2))
for key,col in C.items():
 col={w:v for w,v in col.items()if v!=0};raw+=struct.pack('<II',key,len(col))
 for w,F in col.items():
  ts=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',w,len(ts))
  for(a,b),n in ts:
   z=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(z))+z
original='/tmp/as4-research/7924_triangular_original_AS4K.bin';Path(original).write_bytes(raw);initial='/tmp/as4-research/7924_triangular_first';subprocess.run(['work/7791_S21_one_exact_unit_pivot',original,initial,'5','1',hashlib.sha256(raw).hexdigest()],check=True,stdout=subprocess.DEVNULL);P=json.load(open(initial+'_report.json'));parent=initial+'_matrix.bin.gz';sha=P['output_raw_sha256'];A,_,_=decode(parent);producer='work/7923_stream_S21_small_pool_batch_Gauss_60M_gzip3';verify='work/7859_replay_stream_S21_small_pool_batch'

def independently_replay(tracepath,initial,expected,isha,osha):
 raw=gzip.open(tracepath,'rb').read();at=0;frames=[];checks=0
 def rd(n):
  nonlocal at
  b=raw[at:at+n];assert len(b)==n;at+=n;return b
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def txt():
  n=u32();p=at;return rd(n).decode(),(p,n)
 def item():
  w=u64();qs,qpos=txt();e=struct.unpack('<21q',rd(168));N=S.Integer(0);np=[]
  for _ in range(u32()):
   ex=u32();n=u32();np.append((at,n));co=int(rd(n));N+=co*k**(ex&255)*t**(ex>>8)
  return w,S.Rational(qs)*N*S.prod(f**v for f,v in zip(SF,e)),qpos,np
 def col():
  keypos=at;key,n=u32(),u32();out={};positions=[]
  for _ in range(n):
   w,v,qp,np=item();assert w not in out;out[w]=v;positions.append((qp,np))
  return key,out,keypos,positions
 def known_unit(f):
  n,d=S.fraction(S.cancel(f))
  for F in SF:
   while n!=0 and S.rem(n,F,k,t)==0:n=S.div(n,F,k,t)[0]
   while d!=0 and S.rem(d,F,k,t)==0:d=S.div(d,F,k,t)[0]
  return n!=0 and d!=0 and not(n.free_symbols|d.free_symbols)
 assert(u32(),u32())==(0x41533454,24);ns,nt=u32(),u32();hs,_=txt();assert hs==isha;keys=[u32()for _ in range(ns+nt)];assert keys==list(initial);nf=u32();current={key:dict(c)for key,c in initial.items()};sources=set(keys[:ns])
 for i in range(nf):
  assert u32()==1;steppos=at;assert u32()==i;pcpos=at;pc=u32();pr=u64();key,piv,pivkeypos,pivpositions=col();assert key==pc and pc in sources and pr in piv and known_unit(piv[pr]);assert set(piv)==set(current[pc])
  for w,v in piv.items():assert S.cancel(v-current[pc][w])==0;checks+=1
  count=u32();assert count==len(current)-1;mu={};mupos={}
  for _ in range(count):
   key,c,kpos,positions=col();assert key!=pc and key in current and key not in mu and set(c)<={pr};mu[key]=c.get(pr,0);mupos[key]=positions
  assert set(mu)==set(current)-{pc}
  for key,c in list(current.items()):
   if key==pc:continue
   lam=mu[key];assert S.cancel(lam*piv[pr]-c.get(pr,0))==0;checks+=1
   for w in set(c)|set(piv):
    old=c.get(w,0);new=S.cancel(old-lam*piv.get(w,0));assert S.cancel(new+lam*piv.get(w,0)-old)==0;checks+=1
    if new==0:c.pop(w,None)
    else:c[w]=new
   assert pr not in c
  del current[pc];sources.remove(pc);frames.append({'pc':pc,'row':pr,'step_pos':steppos,'pc_pos':pcpos,'pivot_key_pos':pivkeypos,'pivot_positions':pivpositions,'mu_positions':mupos})
 assert u32()==2**32-1 and u32()==nf;os,_=txt();assert os==osha and u32()==len(sources) and u32()==nt;stop,_=txt();assert at==len(raw)and list(current)==list(expected)
 for key,c in current.items():
  for w in set(c)|set(expected[key]):assert S.cancel(c.get(w,0)-expected[key].get(w,0))==0;checks+=1
 return checks,frames,raw

results=[]
for maxsteps in [4,2]:
 prefix='/tmp/as4-research/7924_triangular_batch'+str(maxsteps)
 with open('work/7924_small_batch'+str(maxsteps)+'_produce.txt','w')as f:subprocess.run([producer,parent,prefix,sha,str(maxsteps),'32','120'],check=True,stdout=f,stderr=subprocess.STDOUT)
 R=json.load(open(prefix+'_report.json'));assert R['completed_steps']==maxsteps and R['status'].startswith('CANDIDATE_');O,_,osh=decode(prefix+'_matrix.bin.gz');checks,frames,traw=independently_replay(prefix+'_trace.bin.gz',A,O,sha,osh)
 with open('work/7924_small_batch'+str(maxsteps)+'_verify.txt','w')as f:subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7924_small_batch'+str(maxsteps)+'_literal_replay',sha,R['trace_raw_sha256'],osh,'verify'],check=True,stdout=f,stderr=subprocess.STDOUT)
 V=json.load(open('work/7924_small_batch'+str(maxsteps)+'_literal_replay.json'));assert V['completed_steps']==maxsteps and V['actual_source_unit_pivots_verified']==maxsteps and V['actual_Gaussian_changed_cell_ZZ_identities']==R['Gaussian_changed_cells_pending_full_ZZ_replay'];results.append({'prefix':prefix,'R':R,'V':V,'checks':checks,'frames':frames,'traw':traw,'O':O})
assert results[0]['R']['all_targets_zero'] and all(not c for c in results[0]['O'].values());assert not results[1]['R']['all_targets_zero'] and results[1]['R']['output_cells']>0
neg=[];case=results[0];R=case['R'];prefix=case['prefix'];osh=R['output_raw_sha256'];frames=case['frames'];traw=case['traw']
# Later-frame pivot remains a known unit after QQ scaling, but ceases to be
# the literal actual transformed source.
qpos,n=frames[1]['pivot_positions'][0][0];bad=bytearray(traw);bad[qpos+n-1:qpos+n]=b'6' if bad[qpos+n-1:qpos+n]!=b'6' else b'7';cases=[('later_pivot_coefficient_correct_new_SHA',bad)]
mp=next(pos[0][1][0]for pos in frames[1]['mu_positions'].values()if pos);pos,n=mp;bad=bytearray(traw);bad[pos+n-1:pos+n]=b'2' if bad[pos+n-1:pos+n]!=b'2' else b'3';cases.append(('later_frame_multiplier_correct_new_SHA',bad))
bad=bytearray(traw);struct.pack_into('<I',bad,frames[1]['step_pos'],0);cases.append(('later_frame_order_duplicate',bad))
bad=bytearray(traw);struct.pack_into('<I',bad,frames[0]['pc_pos'],6000);struct.pack_into('<I',bad,frames[0]['pivot_key_pos'],6000);cases.append(('target_cannot_be_pivot',bad))
bad=bytearray(traw);struct.pack_into('<I',bad,frames[1]['pc_pos'],frames[0]['pc']);struct.pack_into('<I',bad,frames[1]['pivot_key_pos'],frames[0]['pc']);cases.append(('removed_source_cannot_be_reused_as_later_pivot',bad))
for label,bad in cases:
 path=prefix+'_bad_'+label+'.gz';Path(path).write_bytes(gzip.compress(bad,mtime=0));q=subprocess.run([verify,parent,path,prefix+'_matrix.bin.gz','work/7924_reject_'+label,sha,hashlib.sha256(bad).hexdigest(),osh,'verify'],capture_output=True,text=True);assert q.returncode,(label,q.stdout,q.stderr);neg.append(label)
case=results[1];R=case['R'];prefix=case['prefix'];osh=R['output_raw_sha256'];traw=case['traw'];bad=bytearray(gzip.open(prefix+'_matrix.bin.gz','rb').read());pos=16+8+8;n=struct.unpack_from('<I',bad,pos)[0];pos+=4+n+168;assert struct.unpack_from('<I',bad,pos)[0];pos+=4+4;n=struct.unpack_from('<I',bad,pos)[0];pos+=4;bad[pos+n-1:pos+n]=b'2' if bad[pos+n-1:pos+n]!=b'2' else b'3';bsha=hashlib.sha256(bad).hexdigest();badout=prefix+'_changed_actual_output.gz';Path(badout).write_bytes(gzip.compress(bad,mtime=0));bt=bytearray(traw);at=bt.rfind(osh.encode());assert at>=0;bt[at:at+64]=bsha.encode();badtrace=prefix+'_changed_output_footer_trace.gz';Path(badtrace).write_bytes(gzip.compress(bt,mtime=0));q=subprocess.run([verify,parent,badtrace,badout,'work/7924_reject_output_all_new_SHA',sha,hashlib.sha256(bt).hexdigest(),bsha,'verify'],capture_output=True,text=True);assert q.returncode and 'actual batch output coefficient differs' in q.stderr;neg.append('actual_output_and_footer_all3_correct_new_SHA')
badtrace=prefix+'_truncated_trace.gz';Path(badtrace).write_bytes(Path(prefix+'_trace.bin.gz').read_bytes()[:-8]);q=subprocess.run([verify,parent,badtrace,prefix+'_matrix.bin.gz','work/7924_reject_trace_trailer',sha,R['trace_raw_sha256'],osh,'verify'],capture_output=True,text=True);assert q.returncode;neg.append('literal_trace_gzip_trailer_truncation')
q=subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7924_restore_requires_fresh',sha,R['trace_raw_sha256'],osh,'restore'],capture_output=True,text=True);assert q.returncode and 'fresh' in q.stderr;neg.append('restore_refuses_existing_output')
Path(prefix+'_matrix.bin.gz').unlink()
with open('work/7924_small_batch2_restore.txt','w')as f:subprocess.run([verify,parent,prefix+'_trace.bin.gz',prefix+'_matrix.bin.gz','work/7924_small_batch2_literal_restore',sha,R['trace_raw_sha256'],osh,'restore'],check=True,stdout=f,stderr=subprocess.STDOUT)
Rest=json.load(open('work/7924_small_batch2_literal_restore.json'));assert Rest['output_raw_sha256']==osh and Rest['output_cells_restored_without_old_output']==R['output_cells']>0
q=subprocess.run([producer,parent,prefix+'_wrongSHA','0'*64,'2','32','120'],capture_output=True,text=True);assert q.returncode and 'METADATA_INPUT_RAW_SHA' in q.stderr;neg.append('wrong_full_actual_input_SHA')
report={'status':'PASS_SMALL_POOL_STREAMED_BATCH4_AND_BATCH2_INDEPENDENT_SYMPY_ALL_FRAMES_FULL_OUTPUT_AND_ACTUAL_NONZERO_RAW_RESTORATION','producer_source_sha256':hashlib.sha256(Path(producer+'.cpp').read_bytes()).hexdigest(),'verifier_source_sha256':hashlib.sha256(Path(verify+'.cpp').read_bytes()).hexdigest(),'small4':{'completed_steps':4,'independent_Sympy_checks':results[0]['checks'],'all_sources_and_targets_zero':True,'native_full_replay':results[0]['V']},'small2':{'completed_steps':2,'independent_Sympy_checks':results[1]['checks'],'native_full_replay':results[1]['V'],'actual_literal_restore':Rest},'negative_controls':neg,'input_fixture_raw_sha256':sha,'scope':'Small controls only. Every actual original PL batch requires full one-pass actual-column trace replay, all changed-cell ZZ identities and all input/trace/output RAW hashes.'};Path('work/7924_streamed_batch_independent_control_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],results[0]['checks'],results[1]['checks'])
