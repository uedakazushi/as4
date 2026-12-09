from pathlib import Path
prefix=Path('work/3311_formIII_eight_plane_quotient.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'fresh_original_eight_plane_quotient','exec'))
import os,subprocess,re
from flint import fmpq_mpoly
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';results=[]
def parse(text):return fmpq_mpoly(re.sub(r'\bzz\b','v2',re.sub(r'\bhh\b','v1',text)),ctx)
assert all(all(m[1]==m[2]==0 for m in p.monoms())for p in polys+[PP])
for chart in ['v10_one','v10_zero']:
 targets=[g[0],g[6],g[11]*(g[11]+g[-1]*g[10])]if chart=='v10_one'else[ctx.constant(1)];sources=polys+[g[1]*PP-1,g[10]-1 if chart=='v10_one'else g[10],g[2]*g[-1]*(g[-1]-1)*(g[-1]+1)-1]
 script='ring R=0,(hh,zz,v0,v6,v10,v11,ell),dp;short=0;option(redSB);ideal I='+','.join(str(p)for p in polys)+',hh*('+str(PP)+')-1,'+('v10-1'if chart=='v10_one'else'v10')+',zz*ell*(ell-1)*(ell+1)-1;ideal T='+','.join(str(p)for p in targets)+';ideal G=slimgb(I);int i;int j;poly check;for(j=1;j<=ncols(T);j++){if(reduce(T[j],G)!=0){ERROR("TARGET_NOT_MEMBER");}}matrix U=lift(I,T);for(j=1;j<=ncols(T);j++){check=0;for(i=1;i<=ncols(I);i++){check=check+I[i]*U[i,j];}if(check!=T[j]){ERROR("BAD_LIFT");}print("LIFT_TARGET_PASS "+string(j));for(i=1;i<=ncols(I);i++){if(U[i,j]!=0){printf("WEIGHT %s %s %s",j,i,string(U[i,j]));}}}quit;\n';name='work/3313_'+chart;Path(name+'.sing').write_text(script)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=35)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT35\n');results.append({'chart':chart,'status':'TIMEOUT35_NO_CERTIFICATE'});print('LIFT_TIMEOUT',chart,time.monotonic()-start,flush=True);continue
 Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);assert out.returncode==0 and not any(l.lstrip().startswith('?')for l in out.stdout.splitlines());weights={}
 for line in out.stdout.splitlines():
  if line.startswith('WEIGHT '):_,j,i,p=line.split(' ',3);weights.setdefault(int(j)-1,[]).append({'source':int(i)-1,'coefficient':p})
 identities=[]
 for j,T in enumerate(targets):
  ans=sum((parse(r['coefficient'])*sources[r['source']]for r in weights[j]),ctx.constant(0));assert ans==T;identities.append({'target':j,'weights':weights[j]});print('FULL_NATIVE_QQ_CLOSED_EIGHT_PLANE_LIFT_PASS',chart,j,len(weights[j]),time.monotonic()-start,flush=True)
 result={'chart':chart,'status':'FULL_NATIVE_QQ_CLOSED_EIGHT_PLANE_IDENTITY_PASS','source_count':len(sources),'target_polynomials':[str(p)for p in targets],'identities':identities};Path(name+'_identities.json').write_text(json.dumps(result,indent=2)+'\n');results.append({k:result[k]for k in ['chart','status','source_count']})
Path('work/3313_formIII_eight_plane_closed_lifts.json').write_text(json.dumps({'status':'CLOSED_EIGHT_PLANE_LIFT_DISCOVERY','results':results,'normalized_original_source_polynomials':[str(p)for p in polys],'normalized_original_P':str(PP),'seconds':time.monotonic()-start},indent=2)+'\n')
