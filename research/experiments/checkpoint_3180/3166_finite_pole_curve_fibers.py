from pathlib import Path
import ast,json,os,re,subprocess,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
start=time.monotonic();sys.setrecursionlimit(10000)
ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');gg=ctx2.gens();p0=ctx2.constant(0);p1=ctx2.constant(1);envpoly=dict(zip([str(v)for v in gg],gg));helper=Path('work/3161_recover_lex_lift_native_parser.py').read_text();exec(compile(helper[helper.index('def exact('):helper.index('raw=Path(')],'native_RF_parser','exec'))
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';results=[]
for path in sorted(Path('work').glob('3164_*_identities.json')):
 data=json.loads(path.read_text());name=data['curve'];parameter=data['parameter'];k=12 if parameter=='xi'else 13;B=fmpq_mpoly(data['unit_polynomial_B'],ctx2);sources=[fmpq_mpoly(p,ctx2)for p in data['source_polynomials']];targets=[fmpq_mpoly(p,ctx2)for p in data['target_polynomials']]
 factors=sorted(set(r['factor']for r in data['unprocessed_nonunit_factors']))
 for number,textf in enumerate(factors):
  f=fmpq_mpoly(textf,ctx2);assert f.gcd(B).total_degree()==0;co,fac=f.factor();assert len(fac)==1 and int(fac[0][1])==1
  f=f/f.leading_coefficient();degree=int(f.degrees()[k]);fc=[0]*(degree+1)
  for m,c in f.to_dict().items():assert sum(m)==m[k];fc[int(m[k])]=c
  fp=fmpq_poly(fc)
  def inverse(d):
   cs=[0]*(int(d.degrees()[k])+1)
   for m,c in d.to_dict().items():assert sum(m)==m[k];cs[int(m[k])]=c
   gcd,u,v=fmpq_poly(cs).xgcd(fp);assert gcd==1
   return ctx2.from_dict({tuple(i if j==k else 0 for j in range(14)):c for i,c in enumerate(u)if c})
  def reduce(p):return p%f
  def ser(p):return re.sub(r'\b'+parameter+r'\b','a',str(p))
  ss=[reduce(p)for p in sources];tt=[reduce(p)for p in targets];stem='3166_'+name+'_'+str(number);script='ring R=(0,a),(hh,v0,v2,v5,v9),dp;minpoly='+ser(f)+';short=0;option(redSB);ideal J='+','.join(ser(p)for p in ss)+';ideal H='+','.join(ser(p)for p in tt)+';ideal G=std(J);print("FIBER_GB_VDIM "+string(vdim(G)));int i;int j;int okay=1;poly rem;for(j=1;j<=4;j++){rem=reduce(H[j],G);if(rem!=0){okay=0;printf("FIBER_TARGET_REMAINDER %s %s",j,string(rem));}}if(okay){matrix U=lift(J,H);poly check;for(j=1;j<=4;j++){check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,j];}if(check!=H[j]){ERROR("BAD_FINITE_FIBER_LIFT");}print("FINITE_FIBER_LIFT_PASS "+string(j));for(i=1;i<=ncols(J);i++){if(U[i,j]!=0){printf("FINITE_WEIGHT %s %s %s",j,i,string(U[i,j]));}}}}quit;\n';cas=Path('work/'+stem+'.sing');cas.write_text(script)
  try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(cas)],env=env,text=True,capture_output=True,timeout=25)
  except subprocess.TimeoutExpired as exc:Path('work/'+stem+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT25\n');results.append({'curve':name,'factor':textf,'status':'TIMEOUT25_NO_CONCLUSION'});continue
  Path('work/'+stem+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines()),rr.stdout[-1500:];records=[[]for _ in range(4)]
  for line in rr.stdout.splitlines():
   if not line.startswith('FINITE_WEIGHT '):continue
   _,j,i,expr=line.split(' ',3);rat=parse_native(re.sub(r'\ba\b',parameter,expr));value=reduce(rat.n*inverse(reduce(rat.d)));records[int(j)-1].append({'source':int(i)-1,'weight_mod_minpoly':str(value)})
  info=[l for l in rr.stdout.splitlines()if l.startswith(('FIBER_GB_VDIM','FIBER_TARGET_REMAINDER'))]
  status='TARGET_MEMBERSHIP_NOT_ALL; INVESTIGATE'
  if all('FINITE_FIBER_LIFT_PASS '+str(j)in rr.stdout.splitlines()for j in range(1,5)):
   for j,weights in enumerate(records):
    answer=p0
    for r in weights:answer=reduce(answer+reduce(fmpq_mpoly(r['weight_mod_minpoly'],ctx2)*ss[r['source']]))
    assert not reduce(answer-tt[j]),(name,textf,j)
   status='ALL_FOUR_TARGET_IDENTITIES_NATIVE_QQ_NUMBERFIELD_PASS'
  report={'status':status,'curve':name,'parameter':parameter,'irreducible_factor':str(f),'degree':degree,'base_unit_coprime':True,'CAS_info':info,'source_polynomials_mod_minpoly':[str(p)for p in ss],'target_polynomials_mod_minpoly':[str(p)for p in tt],'target_weight_records':records,'seconds':time.monotonic()-start};Path('work/'+stem+'_identities.json').write_text(json.dumps(report,indent=2)+'\n');results.append({k:report[k]for k in ['status','curve','irreducible_factor','degree','CAS_info']});print('FINITE_POLE_FIBER_RESULT',results[-1],time.monotonic()-start,flush=True);Path('work/3166_finite_pole_fiber_summary.json').write_text(json.dumps({'status':'FINITE_NUMBERFIELD_FIBER_REPLAY','results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
