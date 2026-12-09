from pathlib import Path
import json,gzip,pickle,sys,time,os,subprocess,hashlib
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/3144_small594_native_unit_closure.binary.gz','rb')as st:
 parent=pickle.load(st);nb=parent['new_unit_rows'];n=parent['parent_metadata']['source_count'];nt=parent['parent_metadata']['target_count'];allrows=[]
 for i in range(nb+n+nt):p,x,e,loc=pickle.load(st);allrows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
rows=allrows[nb:nb+n];targets=allrows[nb+n:];active=set(parent['active_sources']);basis=[];nodes=[];stage=time.monotonic();calls=0;attempts=[];reason='no_unit_functional_found';env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def serialize(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(int(m[-2]))+')'if m[-2]else'')+('*(eta^'+str(int(m[-1]))+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
def evaluate(r,pivot):
 if pivot['kind']=='coordinate':return r.coefficient(tuple(pivot['monomial']))
 return sum((decode(q)*r.coefficient(tuple(m))for m,q in pivot['weights']),zero)
def functional(r,label):
 global calls
 items=[];seen=set();gg=None
 for m,c in sorted(r.groups().items(),key=lambda z:(z[1].p.total_degree(),len(z[1].p),z[0])):
  lc=c.p.leading_coefficient();p=c.p/lc;key=str(p)
  if key in seen:continue
  seen.add(key);items.append((m,c,lc,p));gg=p if gg is None else gg.gcd(p)
 if not gg or not L(gg).unit():return None
 call=calls;calls+=1;script='ring R=0,(xi,eta),dp;short=0;option(redSB);ideal J='+','.join(serialize(p)for m,c,lc,p in items)+';ideal G=std(J);poly F=xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1);poly T=1;int k;int j;int found=0;for(k=0;k<=12;k++){if(reduce(T,G)==0){ideal H=T;matrix U=lift(J,H);poly check=0;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=T){ERROR("BAD_PARAMETER_UNIT_LIFT");}print("PARAMETER_FUNCTIONAL_UNIT_PASS "+string(k));for(j=1;j<=ncols(J);j++){if(U[j,1]!=0){printf("WEIGHT %s %s",j,string(U[j,1]));}}found=1;break;}T=T*F;}if(found==0){print("NO_F_POWER_IN_RANGE");}quit;\n';path=Path('work/3146_functional_'+str(call)+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=15)
 except subprocess.TimeoutExpired:attempts.append({'call':call,'source':label,'status':'TIMEOUT15'});return None
 Path('work/3146_functional_'+str(call)+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());hit=[l for l in rr.stdout.splitlines()if l.startswith('PARAMETER_FUNCTIONAL_UNIT_PASS ')];attempts.append({'call':call,'source':label,'status':'FOUND'if hit else'NO_F_POWER_LE12'})
 if not hit:return None
 k=int(hit[0].split()[-1]);weights=[]
 for line in rr.stdout.splitlines():
  if not line.startswith('WEIGHT '):continue
  _,ii,ptext=line.split(' ',2);m,c,lc,p=items[int(ii)-1];q=L(fmpq_mpoly(ptext,ctx)/lc,-c.x-k,-c.e-k,tuple(-a-k for a in c.loc));weights.append([list(map(int,m)),q.encode()])
 pivot={'kind':'functional','weights':weights};assert not(evaluate(r,pivot)-one);print('QQ_FUNCTIONAL_FOUND',call,label,k,len(weights),time.monotonic()-stage,flush=True);return pivot,{'F_power':k,'CAS_input_sha256':hashlib.sha256(script.encode()).hexdigest(),'call':call}
print('SMALL601_FUNCTIONAL_CLOSURE_START',len(active),time.monotonic()-start,flush=True)
while active and time.monotonic()-stage<150:
 best=None
 for i in active:
  r=rows[i]
  for m,c in r.groups().items():
   if not c.unit():continue
   q=c.p.leading_coefficient();height=max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());cost=len(r.p)*(1+int(c.p.total_degree())+abs(c.x)+abs(c.e)+sum(abs(k)for k in c.loc));key=(cost,height,i,tuple(map(int,m)))
   if best is None or key<best[0]:best=(key,i,m,c)
 if best is not None:
  _,i,mon,c=best;scale=c.inverse_unit();br=rows[i]*scale;pivot={'kind':'coordinate','monomial':list(map(int,mon))};node={'origin':'source','source':i,'pivot':pivot,'unit_normalization':scale.encode()};active.remove(i)
 else:
  found=None
  for i in sorted(active,key=lambda i:len(rows[i].p))[:5]:
   if time.monotonic()-stage>150:break
   f=functional(rows[i],i)
   if f is not None:pivot,proof=f;br=rows[i];node={'origin':'source','source':i,'pivot':pivot,'unit_normalization':one.encode(),'functional_proof':proof};active.remove(i);found=True;break
  if not found:
   if time.monotonic()-stage<135:
    combo=sorted(active);br=sum((rows[i]for i in combo),zero);f=functional(br,'sum_all')
    if f is not None:pivot,proof=f;node={'origin':'source_sum','sources':combo,'pivot':pivot,'unit_normalization':one.encode(),'functional_proof':proof};found=True
   if not found:break
 assert not(evaluate(br,pivot)-one);basis.append(br);nodes.append(node)
 for h in list(active):
  c=evaluate(rows[h],pivot)
  if c:rows[h]=rows[h]-c*br
  if not rows[h]:active.remove(h)
 for h,r in enumerate(targets):
  c=evaluate(r,pivot)
  if c:targets[h]=r-c*br
 partial={'status':'WIP_EXACT_QQ_UNIT_FUNCTIONAL_DAG_NOT_FRESH_ORIGINAL_PROOF','new_rows':len(basis),'basis_DAG':nodes,'active_sources':sorted(active),'target_terms':[len(r.p)for r in targets],'attempts':attempts,'seconds':time.monotonic()-stage};Path('work/3146_small601_partial_DAG.json').write_text(json.dumps(partial,indent=2,default=int)+'\n');print('SMALL601_ADDED_ROW',len(basis),601+len(basis),len(active),[len(r.p)for r in targets],time.monotonic()-stage,flush=True)
else:reason='complete_or_soft_limit'
report={'status':'EXACT_QQ_SMALL601_FUNCTIONAL_CLOSURE_NOT_FRESH_ORIGINAL_PROOF','parent_metadata':parent,'new_rows':len(basis),'basis_DAG':nodes,'active_sources':sorted(active),'target_terms':[len(r.p)for r in targets],'target_membership':[not r for r in targets],'stop_reason':reason,'attempts':attempts,'stage_seconds':time.monotonic()-stage};Path('work/3146_small601_functional_closure.json').write_text(json.dumps(report,indent=2,default=int)+'\n');path=Path('work/3146_small601_functional_closure.binary.gz');tmp=Path(str(path)+'.tmp')
with gzip.open(tmp,'wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for r in basis+rows+targets:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
tmp.replace(path);print('SMALL601_FUNCTIONAL_CLOSURE_CACHE_SAVED',report['new_rows'],len(active),report['target_membership'],time.monotonic()-start,flush=True)
