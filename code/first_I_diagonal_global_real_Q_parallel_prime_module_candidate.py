"""Bounded Fp31 modular lifting of SUCCESSFUL135-source model.
Max16 primes,4 simultaneousCAS workers,totalRSS2GiB,120s perworker,
600s whole INCLUDING83s prototype. Allcandidate data need nativeQQ replay.
Discarded465source/bigprime-ring/division attempts remain separateWIP.
"""
import argparse,asyncio,gc,json,math,os,resource,subprocess,time
from pathlib import Path
import sympy as sp
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_global_real_Q_parameter_module_finite_replay import parse
from fixed_certificate_archive import write_new_archive
SOURCE='research_inputs/first_I_diagonal_global_real_Q30_and_Pf15_normalized_phase4_polynomial_source.json.gz'

def rr(a,M):
 if not a:return fmpq(0)
 bound=math.isqrt(M//2);r0,r1=M,a;t0,t1=0,1
 while abs(r1)>bound:q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 if not t1 or t1>bound or math.gcd(r1,t1)!=1:return None
 return fmpq(r1,t1)

def input_for(prime,ids):
 tag=f'global_real_Q_primefield_module_{prime}';src=(ROOT/'code/first_I_diagonal_global_real_Q_parameter_module_finite_input.py').read_text().replace('from first_I_reflected_regular_points import ROOT','from first_I_reflected_regular_points import ROOT,archive').replace("json.load(open(ROOT/'work/global_real_Q_weighted_r_actual_source.json'))",f"archive('{SOURCE}')['record']").replace('p=1009;',f'p={prime};').replace("source['actual_columns']","[source['actual_columns'][j]for j in "+repr(ids)+']').replace('global_real_Q_parameter_module_finite.sing',tag+'.sing').replace('ring R=1009,',f'ring R={prime},');exec(compile(src,tag+'_input','exec'),{'__name__':'__main__'});path=ROOT/f'work/{tag}.sing';s=path.read_text();s=s[:s.index('int t=timer;')]+f'''short=0;int t=timer;matrix U;module B=liftstd(M,U);
print("PRIMEFIELD_BASIS_DIMENSIONS");print(size(B));print(nrows(U));print(ncols(U));print(timer-t);
matrix Z=lift(B,T);matrix W=U*Z;matrix Ck=matrix(M*W-T);
int ok=1;int ii;int jj;for(ii=1;ii<=nrows(Ck);ii++){{for(jj=1;jj<=ncols(Ck);jj++){{if(Ck[ii,jj]!=0){{ok=0;}}}}}}
print("PRIMEFIELD_ALL_SOURCE_COEFFICIENTS");print(ok);
if(ok==1){{write("work/{tag}_weights.txt",string(nrows(W))+","+string(ncols(W)));write("work/{tag}_weights.txt",string(W));print("PRIMEFIELD_FULL_WEIGHTS_WRITTEN");}}
quit;
''';path.write_text(s);return tag,path

async def run(prefix=83):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));ids=json.load(open(ROOT/'work/global_real_Q_parameter_module_pruned_source_indices.json'));assert len(ids)==135;primes=[];p=1<<30
 for _ in range(16):p=int(sp.nextprime(p+1));primes.append(p)
 env=dict(os.environ);env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD';active={};maxrss=0;records=[];CRT={};modulus=1;last=None;max_support=0
 def budget():assert prefix+time.monotonic()-st<600,'combined600secondbudget'
 def rss(pid):
  try:return int((Path('/proc')/str(pid)/'statm').read_text().split()[1])*os.sysconf('SC_PAGE_SIZE')
  except(OSError,IndexError):return 0
 async def monitor():
  nonlocal maxrss
  while active:
   current=rss(os.getpid())+sum(rss(pid)for pid in active);maxrss=max(maxrss,current)
   if current>2*1024**3:
    for proc in list(active.values()):proc.kill()
    raise AssertionError('aggregate2GiBmemorybound')
   budget();await asyncio.sleep(0.5)
 async def worker(prime,tag,path):
  outpath=ROOT/f'work/{tag}.out';out=open(outpath,'w');t=time.monotonic();proc=await asyncio.create_subprocess_exec('/tmp/as4-singular/usr/bin/Singular','-q',str(path.relative_to(ROOT)),cwd=ROOT,env=env,stdout=out,stderr=asyncio.subprocess.STDOUT);active[proc.pid]=proc
  try:
   code=await asyncio.wait_for(proc.wait(),timeout=min(120,600-prefix-(time.monotonic()-st)))
  except asyncio.TimeoutError:
   proc.kill();await proc.wait();code=124
  finally:active.pop(proc.pid,None);out.close()
  text=outpath.read_text();rec={'prime':prime,'returncode':code,'seconds':time.monotonic()-t,'success':code==0 and'PRIMEFIELD_FULL_WEIGHTS_WRITTEN'in text and'?'not in text};print('PRIMEFIELD_MODULE_PROFILE',json.dumps(rec),'aggregateRSSmax',maxrss,flush=True);return rec
 try:
  for start in range(0,16,4):
   budget();prepared=[(p,*input_for(p,ids))for p in primes[start:start+4]];gc.collect();jobs=[asyncio.create_task(worker(*item))for item in prepared];await asyncio.sleep(0.05);mon=asyncio.create_task(monitor());batch=await asyncio.gather(*jobs);await mon
   assert all(rec['success']for rec in batch),('boundedprimeworkerfailure',batch)
   for rec in batch:
    records.append(rec);p=rec['prime'];tag=f'global_real_Q_primefield_module_{p}';lines=(ROOT/f'work/{tag}_weights.txt').read_text().splitlines();assert len(lines)==2 and lines[0]=='135,2';co=lines[1].split(',');assert len(co)==270;new={}
    for j,text0 in enumerate(co):
     terms=parse(text0);assert len(terms)<=100000
     for(a,b),c in terms.items():assert a>=0 and b>=0 and a+b<=100;new[(j,a,b)]=c%p
    max_support=max(max_support,len(new));assert max_support<=2000000;iv=pow(modulus%p,-1,p)
    for key in set(CRT)|set(new):a=CRT.get(key,0);CRT[key]=a+modulus*((new.get(key,0)-a)%p*iv%p)
    modulus*=p;budget();print('PRIMEFIELD_CRT_ACCUMULATED',len(records),'modulusbits',modulus.bit_length(),'support',len(CRT),'seconds',time.monotonic()-st,flush=True)
   keys=sorted(CRT);sample=[keys[j]for j in sorted(set([0,1,2,len(keys)//7,len(keys)//3,len(keys)//2,len(keys)-3,len(keys)-2,len(keys)-1]))];fingerprint=[str(rr(CRT[k],modulus))for k in sample];stable=fingerprint==last and'None'not in fingerprint;last=fingerprint
   report={'status':'FINITE_CRT_IN_PROGRESS_NOT_PROOF','profiles':records,'modulus_bits':modulus.bit_length(),'support':len(CRT),'max_aggregate_RSS_bytes':maxrss,'prefix_seconds':prefix,'seconds':time.monotonic()-st};(ROOT/'work/global_real_Q_parameter_module_parallel_progress.json').write_text(json.dumps(report,indent=2)+'\n')
   if not stable:continue
   budget();weights=[{},{}];cache={};bits=0;failed=False
   for at,key in enumerate(keys):
    value=CRT[key]
    if value not in cache:cache[value]=rr(value,modulus)
    q=cache[value]
    if q is None:failed=True;break
    bits=max(bits,abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());assert bits<=40000;j,a,b=key;i,h=divmod(j,2)
    if q:weights[h].setdefault(ids[i],[]).append([a,b,str(q)])
    if at%50000==0:print('PRIMEFIELD_RR_COEFFICIENTS',at,'of',len(keys),'seconds',time.monotonic()-st,flush=True);budget()
   if failed:print('PRIMEFIELD_RR_NOT_READY',len(records),flush=True);continue
   out={'status':'POLYNOMIAL_PARAMETER_MODULE_RATIONAL_WEIGHT_CANDIDATE_REQUIRES_FULL_NATIVE_QQ_REPLAY','proper_source_input':SOURCE,'actual_selected_source_indices':ids,'multiplier_factor':'(r2-1)*(r2*s2-1)*r*s*(s-1)*(s+1)*(r2*s-1)*(r2*s+3)*(s2-98s+1)*(s2+6s+1)','positive_weights':[[[i,sorted(co)]for i,co in sorted(wh.items())]for wh in weights],'prime_records':records,'maximum_reconstructed_coefficient_bits':bits,'maximum_aggregate_RSS_bytes':maxrss,'prefix_seconds_charged':prefix,'seconds':time.monotonic()-st};budget();write_new_archive(ROOT/'work/global_real_Q_parameter_module_rational_weights_candidate.json.gz',out);print('PARAMETER_MODULE_RATIONAL_CANDIDATE_READY','maxbits',bits,'seconds',time.monotonic()-st,flush=True);return out
  raise AssertionError('Preset16primebound_no_charzero_claim')
 finally:
  for proc in list(active.values()):proc.kill()
  (ROOT/'work/global_real_Q_parameter_module_parallel_final_report.json').write_text(json.dumps({'profiles':records,'prefix_seconds':prefix,'seconds':time.monotonic()-st,'max_aggregate_RSS_bytes':maxrss,'candidate_written':(ROOT/'work/global_real_Q_parameter_module_rational_weights_candidate.json.gz').exists()},indent=2)+'\n')
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--prefix-seconds',type=float,default=83);a=ap.parse_args();asyncio.run(run(a.prefix_seconds))
