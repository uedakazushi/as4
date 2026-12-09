from pathlib import Path
import struct,json,time,hashlib,subprocess,os,resource,sys,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from sympy import nextprime

st=time.monotonic();base=Path('work/6326_k2_primitive_univariate_source.bin');raw=base.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;cols=[];keys=[];rows=set()
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};keys.append(key)
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
  for _ in range(nn):
   ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;assert ex&255==0 and ex>>16==0;dd[ex>>8]=co
  col[row]=dd;rows.add(row)
 cols.append(col)
assert pos==len(raw);rows=sorted(rows);root=Path('work/6327_k2_modular_lift');root.mkdir(exist_ok=True);ctx=fmpq_mpoly_ctx.get(('tau',))
env=os.environ.copy();env.update(LD_LIBRARY_PATH='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu:/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-tools/singular-deps/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4-tools/singular-deps/root/usr/share/singular/LIB')
def limited():resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
def fmt(dd,p):
 terms=[]
 for e,c in sorted(dd.items()):
  c%=p
  if not c:continue
  if c>p//2:c-=p
  terms.append('('+str(c)+')'+('*tau^'+str(e)if e else''))
 return '+'.join(terms)if terms else'0'
def parse(path,p):
 lines=path.read_text().splitlines();a,b,power=map(int,lines[0].split());assert(a,b)==(ns,nt)and len(lines)==1+ns*nt
 return power,[{int(e[0]):int(c)%p for e,c in fmpq_mpoly(line,ctx).to_dict().items()}for line in lines[1:]]
def reconstruct(a,m):
 if not a:return(0,1)
 bound=math.isqrt(m//2);r0,r1=m,a;t0,t1=0,1
 while abs(r1)>bound:r0,r1,t0,t1=r1,r0%r1,t1,t0-(r0//r1)*t1
 if not t1 or abs(t1)>bound or math.gcd(r1,t1)!=1:return None
 if t1<0:r1,t1=-r1,-t1
 if (r1-a*t1)%m:return None
 return(r1,t1)
limit=int(sys.argv[1])if len(sys.argv)>1 else 8;prime=1000000007;modulus=1;crt={};profile=None;reports=[];candidate=None
for iteration in range(limit):
 p=prime;prime=int(nextprime(prime));prefix=root/('prime_'+str(p));out=Path(str(prefix)+'.coefficients.txt');script=Path(str(prefix)+'.sing');log=Path(str(prefix)+'.log');tt=time.monotonic()
 if not out.exists():
  with script.open('w')as f:
   f.write('ring r='+str(p)+',(tau),(dp,c);\nshort=0;\n')
   for name,cc in [('baseSources',cols[:ns]),('newTargets',cols[ns:])]:f.write('module '+name+'='+',\n'.join('['+','.join(fmt(col.get(w,{}),p)for w in rows)+']'for col in cc)+';\n')
   f.write('print("LOADED");module gb=std(baseSources);print("STD "+string(size(gb)));\npoly coverFactor=6*tau*(tau-2)*(tau-4)*(9-2*tau);\nmodule rem;int power;\nfor(power=0;power<=3;power++){rem=reduce(coverFactor^power*newTargets,gb);if(size(rem)==0){\nmatrix nn=lift(baseSources,coverFactor^power*newTargets);\nprint("LIFT_COMPUTED_PENDING_INDEPENDENT_CHECK");\nlink ff="ASCII:w '+str(out)+'";write(ff,string(nrows(nn))+" "+string(ncols(nn))+" "+string(power));\nint ii;int jj;for(jj=1;jj<=ncols(nn);jj++){for(ii=1;ii<=nrows(nn);ii++){write(ff,string(nn[ii,jj]));}}close(ff);break;}}\nprint("FINISHED");exit;\n')
  with log.open('w')as f:
   try:ret=subprocess.run(['/workspace/as4-tools/singular-deps/root/usr/bin/Singular','-q',str(script)],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=90,preexec_fn=limited).returncode
   except subprocess.TimeoutExpired:ret=124
  if ret or not out.exists():print('INCONCLUSIVE_PRIME',p,ret,flush=True);break
 assert 'LIFT_COMPUTED_PENDING_INDEPENDENT_CHECK' in log.read_text()and 'FINISHED' in log.read_text()and '   ?' not in log.read_text(),log
 power,values=parse(out,p);thisprofile=(power,tuple(tuple(sorted(v))for v in values))
 if profile is None:profile=thisprofile
 if profile!=thisprofile:print('UNSTABLE_PROFILE',p,flush=True);break
 dense={(j,e):c for j,dd in enumerate(values)for e,c in dd.items()}
 if candidate is not None:
  matches=all((a*pow(b,-1,p))%p==dense.get(k,0)for k,(a,b)in candidate.items())
  print('INDEPENDENT_PRIME_RATIONAL_CANDIDATE_CHECK',p,matches,flush=True)
  if matches:
   lines=[]
   for j in range(ns*nt):
    terms=['('+str(a)+'/'+str(b)+')'+('*tau^'+str(e)if e else'')for(jj,e),(a,b)in sorted(candidate.items())if jj==j and a]
    lines.append('+'.join(terms)if terms else'0')
   Path('work/6327_k2_reconstructed_QQ_proposal.txt').write_text('\n'.join(lines)+'\n')
   report={'status':'RATIONAL_CANDIDATE_INDEPENDENT_PRIME_MATCH_ONLY_REQUIRES_NATIVE_ALLROW_QQ','source_count':ns,'target_count':nt,'cover_exponent':power,'crt_modulus_bits':modulus.bit_length(),'primes':reports,'independent_prime':p,'coefficient_slots':len(candidate),'max_numerator_bits':max(abs(a).bit_length()for a,b in candidate.values()),'max_denominator_bits':max(b.bit_length()for a,b in candidate.values()),'raw_source_sha256':hashlib.sha256(raw).hexdigest(),'seconds':time.monotonic()-st};Path('work/6327_k2_reconstruction_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True);break
 inv=pow(modulus,-1,p)
 for k,a in dense.items():v=crt.get(k,0);crt[k]=v+modulus*((a-v)*inv%p)
 modulus*=p;reports.append({'prime':p,'cover_exponent':power,'seconds':time.monotonic()-tt,'coefficients_sha256':hashlib.sha256(out.read_bytes()).hexdigest()})
 candidate=None
 if len(reports)>=3:
  cc={};failed=0
  for k,a in crt.items():
   result=reconstruct(a,modulus)
   if result is None:failed+=1
   else:cc[k]=result
  print('RECONSTRUCTION',len(reports),'bits',modulus.bit_length(),'failed',failed,'slots',len(crt),flush=True)
  if not failed:candidate=cc
 state={'status':'MODULAR_DISCOVERY_IN_PROGRESS_NOT_CHAR0_PROOF','reports':reports,'modulus_bits':modulus.bit_length(),'stable_profile':True,'seconds':time.monotonic()-st};(root/'progress.json').write_text(json.dumps(state,indent=2)+'\n');print('PRIME_DONE',p,'seconds',time.monotonic()-tt,flush=True)
 if script.exists():script.unlink()
