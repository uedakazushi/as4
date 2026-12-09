from pathlib import Path
import json,sys,time,os,subprocess
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');g=ctx.gens();L,zero,one,decode=make_DLC_Laurent_space(ctx);A=json.loads(Path('work/3156_conditional7_cleared_identities.json').read_text());B=json.loads(Path('work/3161_recovered_lex_conditional7.json').read_text());F=g[-2]*g[-1]*(g[-2]**2-4*g[-1])*(g[-1]-g[-2]+1)*(9*g[-1]-2*g[-2]**2-g[-2]+1);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';results=[]
def ser(p):return '+'.join('('+str(c)+')'+('*(xi^'+str(int(m[-2]))+')'if m[-2]else'')+('*(eta^'+str(int(m[-1]))+')'if m[-1]else'')for m,c in p.to_dict().items())or'0'
for j in range(4):
 p=fmpq_mpoly(A['identities'][j]['multiplier'],ctx);q=fmpq_mpoly(B['identities'][j]['multiplier'],ctx);gg=p.gcd(q);rec={'target':j,'first_degree':int(p.total_degree()),'lex_degree':int(q.total_degree()),'gcd_degree':int(gg.total_degree()),'gcd':str(gg)}
 co,ff=q.factor();rec['lex_factors']=[{'factor':str(h),'power':int(n)}for h,n in ff];print('TWO_COVER_FACTOR_PROFILE',j,rec['first_degree'],rec['lex_degree'],'gcd',gg.total_degree(),[(str(h)[:150],int(n))for h,n in ff],flush=True)
 if not L(gg).unit():rec['status']='COMMON_NONUNIT_CURVE_NOT_COVERED';results.append(rec);continue
 script='ring R=0,(xi,eta),dp;short=0;ideal J='+ser(p)+','+ser(q)+';ideal G=std(J);poly F='+ser(F)+';poly T=1;int k;int i;int found=0;for(k=0;k<=12;k++){if(reduce(T,G)==0){ideal H=T;matrix U=lift(J,H);poly check=J[1]*U[1,1]+J[2]*U[2,1];if(check!=T){ERROR("BAD_COVER_BEZOUT");}print("COVER_UNIT_PASS "+string(k));for(i=1;i<=2;i++){printf("COVER_WEIGHT %s %s",i,string(U[i,1]));}found=1;break;}T=T*F;}if(found==0){print("NO_F_POWER_LE12");print(G);}quit;\n';path=Path('work/3162_two_cover_target_'+str(j)+'.sing');path.write_text(script)
 try:run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=15)
 except subprocess.TimeoutExpired:rec['status']='SCALAR_IDEAL_TIMEOUT15';results.append(rec);continue
 Path('work/3162_two_cover_target_'+str(j)+'.txt').write_text(run.stdout+'\nSTDERR\n'+run.stderr);assert run.returncode==0 and not any(l.lstrip().startswith('?')for l in run.stdout.splitlines());hit=[l for l in run.stdout.splitlines()if l.startswith('COVER_UNIT_PASS ')]
 if hit:
  k=int(hit[0].split()[-1]);weights={}
  for line in run.stdout.splitlines():
   if line.startswith('COVER_WEIGHT '):_,i,w=line.split(' ',2);weights[int(i)-1]=fmpq_mpoly(w,ctx)
  assert weights[0]*p+weights[1]*q==F**k;rec.update(status='FULL_NATIVE_QQ_TWO_COVER_R_UNIT_IDEAL_PASS',F_power=k,weights=[str(weights[i])for i in range(2)]);print('FULL_QQ_TWO_COVER_UNIT_PASS',j,k,flush=True)
 else:rec['status']='NO_F_POWER_LE12_NEEDS_EXCEPTION_OR_ANOTHER_COVER'
 results.append(rec)
Path('work/3162_conditional7_two_cover_parameter_ideals.json').write_text(json.dumps({'status':'EXACT_QQ_COVER_IDEAL_DIAGNOSTIC','results':results,'all4covered':all(r['status']=='FULL_NATIVE_QQ_TWO_COVER_R_UNIT_IDEAL_PASS'for r in results),'seconds':time.monotonic()-start},indent=2)+'\n')
