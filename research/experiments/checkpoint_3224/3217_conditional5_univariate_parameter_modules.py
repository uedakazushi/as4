from pathlib import Path
prefix=Path('work/3216_conditional5_line_degree4_diagnostics.py').read_text().split('for name,X,Y in [')[0]
exec(compile(prefix,'all624_conditional5_sources','exec'))
import os,subprocess,hashlib
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';Fp=g[-2]*g[-1]*(g[-2]**2-4*g[-1])*(g[-1]-g[-2]+1)*(9*g[-1]-2*g[-2]**2-g[-2]+1);reports=[]
def groups(p):
 d={}
 for m,c in p.to_dict().items():d.setdefault(m[:12],{})[(0,)*12+m[-2:]]=c
 return {m:ctx.from_dict(dd)for m,dd in d.items()}
for name,value in [('xi2',fmpq(2)),('xi14over13',fmpq(14,13)),('xi_equals_eta',None)]:
 sp=list(g)
 if value is None:sp[-1]=g[-2];parameter='xi'
 else:sp[-2]=ctx.constant(value);parameter='eta'
 ss=[p.compose(*sp)for p in allp];tt=[p.compose(*sp)for p in targets];B=Fp.compose(*sp);B=B/B.leading_coefficient();SG=[groups(p)for p in ss];TG=[groups(p)for p in tt];mm=sorted(set(m for d in SG+TG for m in d));where={m:i+1 for i,m in enumerate(mm)}
 def vec(d):return '+'.join('('+str(p)+')*gen('+str(where[m])+')'for m,p in d.items())or'0'
 script='ring R=0,('+parameter+'),(c,dp);short=0;option(redSB);module M='+','.join(vec(d)for d in SG)+';module Targets='+','.join(vec(d)for d in TG)+';print("LINE_PARAMETER_MODULE_READY");module G=std(M);print("LINE_PARAMETER_MODULE_STD "+string(ncols(G)));poly B='+str(B)+';int i;int j;int k;int found;vector T;vector rem;vector check;for(j=1;j<=2;j++){T=Targets[j];found=0;for(k=0;k<=12;k++){rem=reduce(T,G);if(rem==0){module H=T;matrix U=lift(M,H);module Q=M*U;check=Q[1]-T;if(check!=0){ERROR("BAD_LINE_PARAMETER_MODULE_LIFT");}print("LINE_MODULE_TARGET_PASS "+string(j)+" "+string(k));for(i=1;i<=ncols(M);i++){if(U[i,1]!=0){printf("LINE_MODULE_WEIGHT %s %s %s",j,i,string(U[i,1]));}}found=1;break;}T=B*T;}if(found==0){print("NO_B_POWER_LE12 "+string(j));}}quit;\n';path=Path('work/3217_'+name+'.sing');path.write_text(script)
 try:rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=40)
 except subprocess.TimeoutExpired as exc:Path('work/3217_'+name+'.txt').write_bytes((exc.stdout or b'')+b'\nTIMEOUT40\n');rec={'line':name,'status':'TIMEOUT40_NO_CONCLUSION'};reports.append(rec);print('LINE_PARAMETER_MODULE_RESULT',rec,time.monotonic()-start,flush=True);continue
 Path('work/3217_'+name+'.txt').write_text(rr.stdout+'\nSTDERR\n'+rr.stderr);assert rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines()),rr.stdout[-1800:];powers={};weights={}
 for line in rr.stdout.splitlines():
  if line.startswith('LINE_MODULE_TARGET_PASS '):_,j,k=line.split();powers[int(j)-1]=int(k)
  elif line.startswith('LINE_MODULE_WEIGHT '):_,j,i,p=line.split(' ',3);q=fmpq_mpoly(p,ctx);assert all(not any(m[:12])for m in q.monoms());weights.setdefault(int(j)-1,[]).append((int(i)-1,q))
 identities=[]
 for j,k in powers.items():
  assert sum((q*ss[i]for i,q in weights[j]),ctx.constant(0))==B**k*tt[j];identities.append({'target':j,'B_power':k,'weights':[[i,str(q)]for i,q in weights[j]]});print('FULL_NATIVE_QQ_LINE_MODULE_IDENTITY_PASS',name,j,k,len(weights[j]),time.monotonic()-start,flush=True)
 digest=hashlib.sha256()
 for p in ss:digest.update(str(p).encode())
 rec={'line':name,'parameter':parameter,'status':'FULL_NATIVE_QQ_CONDITIONAL5_LINE_MODULE_IDENTITIES_PASS'if len(identities)==2 else'LINE_MODULE_COMPLETED_PARTIAL_TARGETS','base_unit_B':str(B),'source_polynomial_sha256':digest.hexdigest(),'source_count':len(ss),'ambient_compact_columns':len(mm),'target_polynomials':[str(p)for p in tt],'identities':identities,'seconds':time.monotonic()-start};Path('work/3217_'+name+'_identities.json').write_text(json.dumps(rec,indent=2)+'\n');reports.append({k:rec[k]for k in ['line','status','source_count','ambient_compact_columns']});print('LINE_PARAMETER_MODULE_RESULT',reports[-1],time.monotonic()-start,flush=True)
Path('work/3217_univariate_parameter_module_summary.json').write_text(json.dumps({'results':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
