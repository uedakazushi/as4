from pathlib import Path
import json,gzip,pickle,sys,time,os,subprocess,hashlib
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();L,zero,one,decode=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');factors=[g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1]
with gzip.open('work/3144_small594_native_unit_closure.binary.gz','rb')as st:
 parent=pickle.load(st);nb=parent['new_unit_rows'];n=parent['parent_metadata']['source_count'];nt=parent['parent_metadata']['target_count'];allrows=[]
 for i in range(nb+n+nt):p,x,e,loc=pickle.load(st);allrows.append(L(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
rows=allrows[nb:nb+n];targets=allrows[nb+n:];active=parent['active_sources'];column={};priority={}
for j,r in enumerate(targets[:5]):
 for m,c in r.groups().items():priority[m]=min(priority.get(m,99),0 if c.unit()else 1)
for i in active:
 for m,c in rows[i].groups().items():
  if m in priority:column.setdefault(m,[]).append((i,c))
def serialize(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(int(m[-2]))+')'if m[-2]else'')+('*(eta^'+str(int(m[-1]))+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
candidates=[]
for m,cc in column.items():
 gg=None
 for i,c in cc:
  gg=c.p if gg is None else gg.gcd(c.p)
  if gg.total_degree()==0:break
 if gg and L(gg).unit():candidates.append((priority[m],sum(len(c.p)for i,c in cc),len(cc),m))
candidates.sort();print('TARGET_UNIT_COLUMN_CANDIDATES',len(candidates),'with_target_unit',sum(p==0 for p,c,n,m in candidates),time.monotonic()-start,flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';attempts=[]
for call,(prior,cost,count,m)in enumerate(candidates[:6]):
 items=[];seen=set()
 for i,c in sorted(column[m],key=lambda z:(z[1].p.total_degree(),len(z[1].p),z[0])):
  lc=c.p.leading_coefficient();p=c.p/lc;removed=[0,0,0]
  for k,F in enumerate(factors):
   while p.total_degree()>0:
    q,rem=divmod(p,F)
    if rem:break
    p=q;removed[k]+=1
  key=str(p)
  if key in seen:continue
  seen.add(key);items.append((i,c,lc,removed,p))
 script='ring R=0,(xi,eta),dp;short=0;option(redSB);ideal J='+','.join(serialize(p)for i,c,lc,removed,p in items)+';ideal G=std(J);poly F=xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1);poly T=1;int k;int j;int found=0;for(k=0;k<=12;k++){if(reduce(T,G)==0){ideal H=T;matrix U=lift(J,H);poly check=0;for(j=1;j<=ncols(J);j++){check=check+J[j]*U[j,1];}if(check!=T){ERROR("BAD_COLUMN_LIFT");}print("UNIT_COLUMN_LIFT_PASS "+string(k));for(j=1;j<=ncols(J);j++){if(U[j,1]!=0){printf("WEIGHT %s %s",j,string(U[j,1]));}}found=1;break;}T=T*F;}if(found==0){print("NO_F_POWER_LE12");}quit;\n';path=Path('work/3149_unit_column_'+str(call)+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=15)
 except subprocess.TimeoutExpired:attempts.append({'call':call,'status':'TIMEOUT15','column':list(map(int,m))});continue
 Path('work/3149_unit_column_'+str(call)+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());hit=[l for l in rr.stdout.splitlines()if l.startswith('UNIT_COLUMN_LIFT_PASS ')];attempts.append({'call':call,'status':'FOUND'if hit else'NO_F_POWER_LE12','column':list(map(int,m))});print('TARGET_COLUMN_RESULT',call,attempts[-1]['status'],len(items),time.monotonic()-start,flush=True)
 if not hit:continue
 k=int(hit[0].split()[-1]);parts=[]
 for line in rr.stdout.splitlines():
  if not line.startswith('WEIGHT '):continue
  _,ii,ptext=line.split(' ',2);i,c,lc,removed,p=items[int(ii)-1];q=L(fmpq_mpoly(ptext,ctx)/lc,-c.x-k,-c.e-k,tuple(-a-b-k for a,b in zip(c.loc,removed)));parts.append((i,q))
 assert parts;answer=sum((q*rows[i].coefficient(m)for i,q in parts),zero);assert not(answer-one);br=sum((q*rows[i]for i,q in parts),zero);assert not(br.coefficient(m)-one)
 report={'status':'EXACT_QQ_TARGET_GUIDED_UNIT_COLUMN_PASS_NOT_FRESH_ORIGINAL_PROOF','parent':'work/3144_small594_native_unit_closure.binary.gz','column':list(map(int,m)),'source_parts':[[i,q.encode()]for i,q in parts],'F_power':k,'known_unit_factors_removed_from_scalar_coefficients':True,'basis_vector_terms':len(br.p),'target_unit_column_priority':prior,'candidate_count':len(candidates),'attempts':attempts,'seconds':time.monotonic()-start};Path('work/3149_target_guided_unit_column.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print('FULL_QQ_NATIVE_UNIT_COLUMN_PASS',len(parts),len(br.p),time.monotonic()-start,flush=True);break
else:Path('work/3149_target_guided_unit_column.json').write_text(json.dumps({'status':'NO_TARGET_UNIT_COLUMN_FOUND_IN_SELECTED_ATTEMPTS','candidate_count':len(candidates),'attempts':attempts,'seconds':time.monotonic()-start},indent=2,default=int)+'\n')
