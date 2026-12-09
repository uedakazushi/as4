from pathlib import Path
import json,gzip,pickle,sys,time,os,subprocess,hashlib
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/3144_small594_native_unit_closure.binary.gz','rb')as st:
 parent=pickle.load(st);nb=parent['new_unit_rows'];n=parent['parent_metadata']['source_count'];nt=parent['parent_metadata']['target_count'];rows=[]
 for i in range(nb+n+nt):p,x,e,loc=pickle.load(st);rows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
rows=rows[nb:nb+n];active=parent['active_sources'];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def serialize(p):
 return '+'.join('('+str(c)+')'+('*(xi^'+str(int(m[-2]))+')'if m[-2]else'')+('*(eta^'+str(int(m[-1]))+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
attempts=[]
for source in sorted(active,key=lambda i:len(rows[i].p))[:5]:
 r=rows[source];items=[];seen=set();gg=None
 for m,c in sorted(r.groups().items(),key=lambda z:(z[1].p.total_degree(),len(z[1].p),z[0])):
  lc=c.p.leading_coefficient();p=c.p/lc;key=str(p)
  if key in seen:continue
  seen.add(key);items.append((m,c,lc,p));gg=p if gg is None else gg.gcd(p)
 if not L(gg).unit():attempts.append({'source':source,'status':'COMMON_NONUNIT_CONTENT','content':str(gg)});continue
 script='ring R=0,(xi,eta),dp;short=0;option(redSB);ideal J='+','.join(serialize(p)for m,c,lc,p in items)+';ideal G=std(J);print("PARAMETER_GB_SIZE "+string(ncols(G)));poly F=xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1);poly T=1;int k;int found=0;int j;for(k=0;k<=12;k++){if(reduce(T,G)==0){ideal H=T;matrix U=lift(J,H);poly check=0;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=T){ERROR("BAD_PARAMETER_UNIT_LIFT");}print("PARAMETER_FUNCTIONAL_UNIT_PASS "+string(k));for(j=1;j<=ncols(J);j++){if(U[j,1]!=0){printf("WEIGHT %s %s",j,string(U[j,1]));}}found=1;break;}T=T*F;}if(found==0){print("NO_F_POWER_IN_RANGE");}quit;\n';path=Path('work/3145_parameter_functional_source_'+str(source)+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=20)
 except subprocess.TimeoutExpired as exc:attempts.append({'source':source,'status':'TIMEOUT20'});print('PARAMETER_FUNCTIONAL_TIMEOUT20',source,flush=True);continue
 output=rr.stdout+'\nSTDERR\n'+rr.stderr;Path('work/3145_parameter_functional_source_'+str(source)+'.txt').write_text(output);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines())
 hit=[l for l in rr.stdout.splitlines()if l.startswith('PARAMETER_FUNCTIONAL_UNIT_PASS ')];attempts.append({'source':source,'status':'FOUND'if hit else'NO_F_POWER_LE12','coefficients':len(items)});print('PARAMETER_FUNCTIONAL_RESULT',source,attempts[-1]['status'],len(items),time.monotonic()-start,flush=True)
 if not hit:continue
 k=int(hit[0].split()[-1]);weights=[]
 for line in rr.stdout.splitlines():
  if not line.startswith('WEIGHT '):continue
  _,ii,ptext=line.split(' ',2);m,c,lc,p=items[int(ii)-1];w=fmpq_mpoly(ptext,ctx);q=L(w/fmpq(lc),-c.x-k,-c.e-k,tuple(-a-k for a in c.loc));weights.append((m,q))
 assert weights;answer=sum((q*r.coefficient(m)for m,q in weights),zero);assert not(answer-one)
 report={'status':'EXACT_QQ_PARAMETER_FUNCTIONAL_UNIT_IDENTITY_PASS_NOT_FRESH_ORIGINAL_PROOF','source':source,'F_power':k,'weights':[[list(map(int,m)),q.encode()]for m,q in weights],'parameter_ideal_coefficients':len(items),'nonzero_weights':len(weights),'CAS_input':script,'CAS_output':output,'attempts':attempts,'seconds':time.monotonic()-start};Path('work/3145_small601_parameter_functional.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print('FULL_QQ_FUNCTIONAL_UNIT_IDENTITY_PASS',source,k,len(weights),time.monotonic()-start,flush=True);break
else:Path('work/3145_small601_parameter_functional.json').write_text(json.dumps({'status':'NO_FUNCTIONAL_FOUND_IN_SELECTED_ATTEMPTS','attempts':attempts,'seconds':time.monotonic()-start},indent=2)+'\n')
