from pathlib import Path
import json,struct,gzip,hashlib,subprocess,sympy as S,runpy,time
source=Path('work/7792_S21_Gaussian_independent_controls_and_actual.py').read_text();exec(source[:source.index('C={10:')]);single='work/7791_S21_one_exact_unit_pivot';exe='work/7796_S21_verified_batch_Gaussian';C={10:{16:12*(k+2)*SF[4],256:k*t*(t+7),4096:k-7},20:{16:t*(k+7),256:k*k+t*t,4096:t-7},30:{256:5*(2*k+1)*(k+5)*(5*k+1)*t},40:{4096:7*(k-5)*(5*k-1)}};C[6000]={w:S.expand(k*C[10].get(w,0)+t*C[20].get(w,0)+k*t*C[40].get(w,0))for w in[16,256,4096]};C[6001]={16:(k-5)*(5*k-1),256:(t-7)*(k-3),4096:k+7};raw=bytearray(struct.pack('<IIII',0x4153344B,0,4,2))
for key,col in C.items():
 raw+=struct.pack('<II',key,len(col))
 for word,F in col.items():
  terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
  for(a,b),n in terms:
   text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
parent='/tmp/as4-research/7797_batch_control_AS4K.bin';Path(parent).write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();base='/tmp/as4-research/7797_batch_control';subprocess.run([single,parent,base+'_first','10','16',sha],check=True,stdout=subprocess.DEVNULL);first=base+'_first_matrix.bin.gz';Q=json.load(open(base+'_first_report.json'));args=[exe,first,base+'_batch',Q['output_raw_sha256'],'10','20'];subprocess.run(args,check=True,stdout=subprocess.DEVNULL);R=json.load(open(base+'_batch_report.json'));assert R['completed_steps']==2 and R['all_targets_zero']and R['stop']=='all_targets_zero';O,_,_=decode(base+'_batch_matrix.bin.gz');assert all(not v for v in O.values());A,_,ash=decode(first)
# Independent literal-trace replay uses Sympy rational functions, not the C++
# known-unit normalizer or its changed-cell checker.
def replay(tracepath,initial,initial_sha,expected_output,expected_sha):
 raw=gzip.open(tracepath,'rb').read();at=0;first_coef=None
 def rd(n):
  nonlocal at
  b=raw[at:at+n];assert len(b)==n;at+=n;return b
 def u32():return struct.unpack('<I',rd(4))[0]
 def u64():return struct.unpack('<Q',rd(8))[0]
 def text():return rd(u32()).decode()
 def item():
  nonlocal first_coef
  word=u64();q=S.Rational(text());powers=struct.unpack('<21q',rd(168));N=S.Integer(0)
  for _ in range(u32()):
   ex=u32();n=u32();pos=at;coef=int(rd(n));N+=coef*k**(ex&255)*t**(ex>>8)
   if first_coef is None and coef:first_coef=(pos,n)
  return word,q*N*S.prod(F**e for F,e in zip(SF,powers)),N
 def col():
  key=u32();n=u32();out={}
  for _ in range(n):w,value,N=item();assert w not in out;out[w]=value
  return key,out
 assert(u32(),u32())==(0x41533454,21);ns,nt=u32(),u32();assert text()==initial_sha;keys=[u32()for _ in range(ns+nt)];assert keys==list(initial);sources=set(keys[:ns]);current={key:dict(c)for key,c in initial.items()};steps=0;checks=0;mutate=None
 while True:
  marker=u32()
  if marker==2**32-1:break
  assert marker==1 and u32()==steps;pc=u32();pr=u64();key,pivot=col();assert key==pc and pc in sources and pr in pivot;assert set(pivot)==set(current[pc]);assert all(S.cancel(v-current[pc][w])==0 for w,v in pivot.items());lam={}
  for _ in range(u32()):
   key=u32();first_coef=None;word,value,N=item();assert word==pr and key!=pc and key in current and key not in lam
   if mutate is None and first_coef:mutate=first_coef
   assert S.cancel(value-current[key].get(pr,0)/pivot[pr])==0;lam[key]=value;checks+=1
  for key,c in list(current.items()):
   if key==pc:continue
   assert key in lam or S.cancel(c.get(pr,0))==0
   L=lam.get(key,0)
   for w,v in pivot.items():
    new=S.cancel(c.get(w,0)-L*v);assert S.cancel(new+L*v-c.get(w,0))==0;checks+=1
    if new==0:c.pop(w,None)
    else:c[w]=new
   assert pr not in c
  del current[pc];sources.remove(pc);steps+=1
 assert u32()==steps and text()==expected_sha;assert u32()==len(sources)and u32()==nt;stop=text();assert at==len(raw);assert list(current)==list(expected_output)
 for key,c in current.items():
  for w in set(c)|set(expected_output[key]):assert S.cancel(c.get(w,0)-expected_output[key].get(w,0))==0;checks+=1
 return steps,checks,mutate,raw
steps,checks,position,traw=replay(base+'_batch_trace.bin.gz',A,ash,O,R['output_raw_sha256']);assert steps==2 and checks>0
pos,n=position;bad=bytearray(traw);digit=pos+n-1;bad[digit:digit+1]=b'1'if bad[digit:digit+1]!=b'1'else b'2';path=base+'_changed_actual_multiplier_trace.gz';Path(path).write_bytes(gzip.compress(bad,mtime=0))
try:replay(path,A,ash,O,R['output_raw_sha256'])
except AssertionError:pass
else:raise AssertionError('Modified actual multiplier was accepted')
zero=args.copy();zero[2]=base+'_time0';zero[5]='0';subprocess.run(zero,check=True,stdout=subprocess.DEVNULL);Z=json.load(open(zero[2]+'_report.json'));assert Z['completed_steps']==0 and not Z['all_targets_zero']and Z['output_raw_sha256']==ash
wrong=args.copy();wrong[2]=base+'_wrongSHA';wrong[3]='0'*64;q=subprocess.run(wrong,capture_output=True,text=True);assert q.returncode
Path('work/7797_S21_batch_independent_control_certificate.json').write_text(json.dumps({'status':'PASS_TWO_BATCH_PIVOTS_ALL_ZERO_TARGETS_INDEPENDENT_SYMPY_LITERAL_TRACE_REPLAY','completed_steps':steps,'independent_Sympy_inverse_checks':checks,'modified_actual_trace_multiplier_rejected_with_correct_gzip':True,'zero_time_budget_preserves_matrix_bytes_and_reports_incomplete':True,'wrong_input_RAW_SHA_rejected':True},indent=2)+'\n');print('S21_BATCH_INDEPENDENT_TWO_STEP_TRACE_REPLAY_CONTROLS_PASS',flush=True)
start=time.monotonic();args=[exe,'/tmp/as4-research/7792_original_PL_S21_first_pivot_matrix.bin.gz','/tmp/as4-research/7797_original_PL_S21_batch10','29d77e86d24c8dd891a58e04975467d8d7fdc764dc228cd769e5e031d9c66187','10','35'];subprocess.run(args,check=True);R=json.load(open(args[2]+'_report.json'));Path('work/7797_original_PL_S21_batch10_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print('S21_ORIGINAL_BATCH10_DONE',R['completed_steps'],R['output_rows'],R['all_targets_zero'],time.monotonic()-start,flush=True)
