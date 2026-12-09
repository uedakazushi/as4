from pathlib import Path
prefix=Path('work/3186_conditional_five_planes.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_conditional5_point_sources','exec'))
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');gg=ctx2.gens();results=[]
for name,value in [('p2',fmpq(2)),('p14over13',fmpq(14,13))]:
 sp=list(g);sp[-2]=ctx.constant(value);sp[-1]=ctx.constant(value);pp=[p.compose(*sp)for p in polys];indices=[i for i,p in enumerate(pp)if p];pp=[pp[i]for i in indices];PP=P.compose(*sp);assert value*value*(value**2-4*value)*(9*value-2*value**2-value+1)
 script='ring R=0,(hh,v0,v2,v5,v6,v10,v9),dp;short=0;option(redSB);ideal J='+','.join(ser(p)for p in pp)+',hh*('+ser(PP)+')-1;ideal T=v6,v10;ideal G=slimgb(J);print("POINT_GB_DIM "+string(dim(G)));if(dim(G)==0){print("POINT_GB_VDIM "+string(vdim(G)));}int i;int j;int k;int found;poly H;poly check;for(j=1;j<=2;j++){found=0;for(k=1;k<=16;k++){H=T[j]^k;if(reduce(H,G)==0){ideal Targets=H;matrix U=lift(J,Targets);check=0;for(i=1;i<=ncols(J);i++){check=check+J[i]*U[i,1];}if(check!=H){ERROR("BAD_INTERSECTION_TARGET_LIFT");}print("POINT_TARGET_POWER_PASS "+string(j)+" "+string(k));for(i=1;i<=ncols(J);i++){if(U[i,1]!=0){printf("POINT_WEIGHT %s %s %s",j,i,string(U[i,1]));}}found=1;break;}}if(found==0){print("POINT_TARGET_UNRESOLVED "+string(j));}}quit;\n';path=Path('work/3223_'+name+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=30)
 except subprocess.TimeoutExpired as exc:Path('work/3223_'+name+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT30\n');results.append({'point':name,'status':'TIMEOUT30_NO_CONCLUSION'});continue
 Path('work/3223_'+name+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());powers={};weights={}
 for line in rr.stdout.splitlines():
  if line.startswith('POINT_TARGET_POWER_PASS '):_,j,k=line.split();powers[int(j)-1]=int(k)
  elif line.startswith('POINT_WEIGHT '):_,j,i,p=line.split(' ',3);weights.setdefault(int(j)-1,[]).append({'source':int(i)-1,'coefficient':p})
 ss=[ctx2.from_dict(p.to_dict())for p in pp]+[gg[11]*ctx2.from_dict(PP.to_dict())-1];tt=[gg[6],gg[10]];identities=[]
 for j,k in powers.items():
  assert sum((fmpq_mpoly(r['coefficient'],ctx2)*ss[r['source']]for r in weights[j]),ctx2.constant(0))==tt[j]**k;identities.append({'target':j,'power':k,'weights':weights[j]});print('FULL_NATIVE_QQ_INTERSECTION_IDENTITY_PASS',name,j,k,time.monotonic()-start,flush=True)
 report={'status':'BOTH_INTERSECTION_TARGET_POWERS_NATIVE_QQ_PASS'if len(identities)==2 else'INTERSECTION_UNRESOLVED_TARGETS','point':name,'xi':str(value),'eta':str(value),'source_indices':indices,'source_polynomials':[str(p)for p in ss],'target_polynomials':[str(p)for p in tt],'identities':identities,'CAS_info':[l for l in rr.stdout.splitlines()if l.startswith('POINT_GB_')],'seconds':time.monotonic()-start};Path('work/3223_'+name+'_identities.json').write_text(json.dumps(report,indent=2)+'\n');results.append({k:report[k]for k in ['point','status','CAS_info']});print('INTERSECTION_RESULT',results[-1],time.monotonic()-start,flush=True)
Path('work/3223_line_intersection_summary.json').write_text(json.dumps({'results':results,'seconds':time.monotonic()-start},indent=2)+'\n')
