from pathlib import Path
import json,gzip,pickle,sys,time,os,subprocess,math,hashlib
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');factors=[g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1]
with gzip.open('work/3144_small594_native_unit_closure.binary.gz','rb')as st:
 parent=pickle.load(st);nb=parent['new_unit_rows'];n=parent['parent_metadata']['source_count'];nt=parent['parent_metadata']['target_count'];allrows=[]
 for i in range(nb+n+nt):p,x,e,loc=pickle.load(st);allrows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
rows=allrows[nb:nb+n];targets=allrows[nb+n:];active=parent['active_sources'];norm=[]
def primitive(r):
 p=r.p;removed=[0,0,0]
 for k,F in enumerate(factors):
  while p:
   q,rem=divmod(p,F)
   if rem:break
   p=q;removed[k]+=1
 rec=codec.pack_polynomial(p);den,dim,width,ex,nums=rec;gg=0
 for a in nums:
  gg=math.gcd(gg,a)
  if gg==1:break
 assert gg>0;p=p*fmpq(den,gg);assert all(c.denominator==1 for c in p.coeffs());return p,{'removed_DLC_powers':removed,'rational_scale':[den,gg],'old_unit_shifts':[r.x,r.e,list(r.loc)]}
sources=[]
for i in active:p,meta=primitive(rows[i]);sources.append(p);norm.append({'source':i,**meta})
TS=[];tn=[]
for r in targets[:5]:p,meta=primitive(r);TS.append(p);tn.append(meta)
monset=set()
def groups(p):
 d={}
 for m,c in p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 return {m:ctx.from_dict(dd)for m,dd in d.items()}
SG=[groups(p)for p in sources];TG=[groups(p)for p in TS]
for d in SG+TG:monset.update(d)
mons=sorted(monset);where={m:i+1 for i,m in enumerate(mons)};N=len(mons)
def ser(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(int(m[-2]))+')'if m[-2]else'')+('*(eta^'+str(int(m[-1]))+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
def vector(d):return '+'.join('('+ser(p)+')*gen('+str(where[m])+')'for m,p in d.items())or'0'
script='ring R=0,(xi,eta),(c,dp);short=0;option(redSB);module M='+','.join(vector(d)for d in SG)+';module Targets='+','.join(vector(d)for d in TG)+';print("SMALL_PARAMETER_MODULE_READY");module G=std(M);print("SMALL_PARAMETER_MODULE_GB_COMPLETE "+string(ncols(G)));poly F=xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1);int j;int k;int a;int i;int found;int iszero;vector T;vector rem;vector check;for(j=1;j<=5;j++){T=Targets[j];found=0;for(k=0;k<=12;k++){rem=reduce(T,G);iszero=1;for(a=1;a<='+str(N)+';a++){if(rem[a]!=0){iszero=0;break;}}if(iszero==1){module H=T;matrix U=lift(M,H);module Q=M*U;check=Q[1]-T;for(a=1;a<='+str(N)+';a++){if(check[a]!=0){ERROR("BAD_MODULE_LIFT");}}print("MODULE_TARGET_PASS "+string(j)+" "+string(k));for(i=1;i<=ncols(M);i++){if(U[i,1]!=0){printf("MODULE_WEIGHT %s %s %s",j,i,string(U[i,1]));}}found=1;break;}T=F*T;}if(found==0){print("MODULE_TARGET_NOT_FOUND "+string(j));}}quit;\n';path=Path('work/3151_small601_parameter_module_lift.sing');path.write_text(script);meta={'status':'EXACT_QQ_SMALL_PARAMETER_MODULE_PREPARED_NOT_A_RESULT','source_count':len(sources),'ambient_compact_columns':N,'source_normalizations':norm,'target_normalizations':tn,'input_bytes':len(script),'input_sha256':hashlib.sha256(script.encode()).hexdigest(),'preparation_seconds':time.monotonic()-start};Path('work/3151_small601_parameter_module_lift.json').write_text(json.dumps(meta,indent=2,default=int)+'\n');print('SMALL_QQ_PARAMETER_MODULE_PREPARED',len(sources),N,len(script),time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=90);Path('work/3151_small601_parameter_module_lift_CAS.txt').write_text(run.stdout+'\nSTDERR\n'+run.stderr);assert run.returncode==0 and not any(l.lstrip().startswith('?')for l in run.stdout.splitlines());hits={};ww={}
 for line in run.stdout.splitlines():
  if line.startswith('MODULE_TARGET_PASS '):_,j,k=line.split();hits[int(j)-1]=int(k)
  elif line.startswith('MODULE_WEIGHT '):_,j,i,p=line.split(' ',3);ww.setdefault(int(j)-1,[]).append((int(i)-1,fmpq_mpoly(p,ctx)))
 F=g[-2]*g[-1]*factors[0]*factors[1]*factors[2];identity=[]
 for j,k in hits.items():
  assert sum((w*sources[i]for i,w in ww[j]),ctx.constant(0))==F**k*TS[j];identity.append({'target':j,'F_power':k,'weights':[[i,str(w)]for i,w in ww[j]]});print('FULL_NATIVE_QQ_MODULE_TARGET_IDENTITY_PASS',j,k,len(ww[j]),time.monotonic()-start,flush=True)
 meta.update(status='FULL_QQ_PARAMETER_MODULE_IDENTITIES_PASS_NOT_FRESH_ORIGINAL_PROOF'if identity else'PARAMETER_MODULE_COMPLETED_NO_TARGET_LIFT',identities=identity)
except subprocess.TimeoutExpired as exc:
 Path('work/3151_small601_parameter_module_lift_CAS.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT90\n');meta['status']='SMALL_PARAMETER_MODULE_QQ_TIMEOUT90_NO_CONCLUSION';print(meta['status'],time.monotonic()-start,flush=True)
meta['seconds']=time.monotonic()-start;Path('work/3151_small601_parameter_module_lift.json').write_text(json.dumps(meta,indent=2,default=int)+'\n')
