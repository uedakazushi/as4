from pathlib import Path
import json,gzip,pickle,sys,time,os,subprocess
sys.path.insert(0,'code');sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');g=ctx.gens();LL,z0,z1,dec=make_DLC_Laurent_space(ctx);codec=import_module('2977_native_polynomial_binary');factors=[g[-2]**2-4*g[-1],g[-1]-g[-2]+1,9*g[-1]-2*g[-2]**2-g[-2]+1]
with gzip.open('work/3189_conditional5_degree4_unit_residual.binary.gz','rb')as st:
 parent=pickle.load(st);allrows=[]
 for i in range(parent['selected_count']+parent['target_count']):p,x,e,loc=pickle.load(st);allrows.append(LL(codec.unpack_polynomial(p,ctx),x,e,loc))
 assert pickle.load(st)['complete']
rows={i:allrows[i]for i in parent['active_source_indices']};targets=allrows[parent['selected_count']:];active=set(rows);nodes=[];attempts=[];calls=0;env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def exact(a,b):q,r=divmod(a,b);assert not r;return q
def lift(m,cc):
 global calls
 number=calls;calls+=1;items=[];seen=set()
 for i,c in sorted(cc,key=lambda z:(int(z[1].p.total_degree()),len(z[1].p))):
  lc=c.p.leading_coefficient();p=c.p/lc;removed=[0,0,0]
  for k,F in enumerate(factors):
   while p.total_degree()>0:
    q,r=divmod(p,F)
    if r:break
    p=q;removed[k]+=1
  if str(p)in seen:continue
  seen.add(str(p));items.append((i,c,lc,removed,p))
 script='ring R=0,(xi,eta),dp;short=0;option(redSB);ideal J='+','.join(str(p)for i,c,lc,removed,p in items)+';ideal G=std(J);poly F=xi*eta*(xi^2-4*eta)*(eta-xi+1)*(9*eta-2*xi^2-xi+1);poly T=1;int k;int i;for(k=0;k<=12;k++){if(reduce(T,G)==0){ideal H=T;matrix U=lift(J,H);poly check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,1];}if(check!=T){ERROR("BAD_COND5_UNIT_LIFT");}print("UNIT_LIFT_PASS "+string(k));for(i=1;i<=ncols(J);i++){if(U[i,1]!=0){printf("COLUMN_WEIGHT %s %s",i,string(U[i,1]));}}break;}T=T*F;}quit;\n';path=Path('work/3190_cond5_unit_'+str(number)+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=10)
 except subprocess.TimeoutExpired:attempts.append({'call':number,'status':'TIMEOUT10'});return None
 Path('work/3190_cond5_unit_'+str(number)+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());hit=[l for l in rr.stdout.splitlines()if l.startswith('UNIT_LIFT_PASS ')];attempts.append({'call':number,'status':'FOUND'if hit else'NO_F_POWER_LE12','generators':len(items),'compact_column':list(map(int,m))})
 if not hit:return None
 k=int(hit[0].split()[-1]);parts=[]
 for line in rr.stdout.splitlines():
  if not line.startswith('COLUMN_WEIGHT '):continue
  _,j,text=line.split(' ',2);i,c,lc,removed,p=items[int(j)-1];q=LL(fmpq_mpoly(text,ctx)/lc,-c.x-k,-c.e-k,tuple(-a-b-k for a,b in zip(c.loc,removed)));parts.append((i,q))
 assert parts and not(sum((q*rows[i].coefficient(m)for i,q in parts),z0)-z1);return parts,k
print('COND5_TARGET_UNIT_COLUMN_START',len(active),time.monotonic()-start,flush=True);stage=time.monotonic();reason='no_unit_column'
while active and not all(not r for r in targets)and time.monotonic()-stage<100:
 priority={}
 for r in targets:
  for m,c in r.groups().items():priority[m]=min(priority.get(m,9),0 if c.unit()else 1)
 columns={};direct=[]
 for i in active:
  for m,c in rows[i].groups().items():
   if m not in priority:continue
   columns.setdefault(m,[]).append((i,c))
   if c.unit():direct.append((priority[m],len(rows[i].p),i,m,c))
 found=None
 if direct:
  _,_,i,m,c=min(direct,key=lambda z:z[:3]);parts=[(i,c.inverse_unit())];found=parts,0;kind='direct_existing_unit'
 else:
  candidates=[]
  for m,cc in columns.items():
   gg=cc[0][1].p
   for i,c in cc[1:]:
    if gg.total_degree()==0:break
    gg=gg.gcd(c.p)
   if LL(gg).unit():candidates.append((priority[m],sum(len(c.p)for i,c in cc),len(cc),m))
  for _,_,_,m in sorted(candidates)[:6]:
   found=lift(m,columns[m]);kind='verified_parameter_Bezout_unit_column'
   if found is not None:break
 if found is None:break
 parts,k=found;br=sum((q*rows[i]for i,q in parts),z0);assert not(br.coefficient(m)-z1)
 for i in list(active):
  c=rows[i].coefficient(m)
  if c:rows[i]=rows[i]-c*br
  if not rows[i]:active.remove(i)
 for j,r in enumerate(targets):
  c=r.coefficient(m)
  if c:targets[j]=r-c*br
 nodes.append({'kind':kind,'column':list(map(int,m)),'F_power':k,'parts':[[i,q.encode()]for i,q in parts]});rec={'status':'EXACT_QQ_CONDITIONAL5_TARGET_UNIT_COLUMNS_NOT_FRESH_ORIGINAL_PROOF','new_rows':len(nodes),'source_basis_DAG':nodes,'active_source_indices':sorted(active),'target_membership':[not r for r in targets],'target_terms':[len(r.p)for r in targets],'attempts':attempts,'seconds':time.monotonic()-start};Path('work/3190_conditional5_target_unit_columns.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('COND5_NEW_UNIT_COLUMN',len(nodes),len(active),rec['target_membership'],rec['target_terms'],time.monotonic()-start,flush=True)
print('COND5_TARGET_UNIT_COLUMN_FINISHED',len(nodes),[not r for r in targets],time.monotonic()-start,flush=True)
