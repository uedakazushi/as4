import sys,os,subprocess,time,re,json
from pathlib import Path
case=sys.argv[1];base='work/1506_lambda3_F0_'+case;src=Path('work/1504_lambda3_onezero_F0_finite_global_QQ.sing').read_text();head=src.split(';ideal G=slimgb(J);')[0];factors={'I':'ell^2+1','zero':'ell^2+4*ell+1','disc':'3*ell^2+4*ell+3'}
if case=='generic_cover':
 text=Path('work/1477_lambda3_onezero_F0_finite_fglm.out').read_text();targets=[line.split('=',1)[1]for line in text.splitlines()if re.match(r'H\[\d+\]=',line)];head+=';ideal TARGET='+','.join(targets);check='ideal RED=reduce(TARGET,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Targetnotnecessary");}}'
else:head+=';J=J,'+factors[case];check=''
script=head+';ideal G=slimgb(J);'+check+'print("F0_GLOBAL_REPLAY_PASS");dim(G);vdim(G);ncols(G);G;quit;';Path(base+'.sing').write_text(script);env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD');start=time.monotonic()
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+'.sing'],capture_output=True,text=True,env=env,timeout=90);Path(base+'.out').write_text(rr.stdout);Path(base+'.err').write_text(rr.stderr);okay=rr.returncode==0 and not rr.stderr and not any(line.lstrip().startswith('?')for line in rr.stdout.splitlines())and'F0_GLOBAL_REPLAY_PASS'in rr.stdout;print('F0_GLOBAL_REPLAY',case,okay,'SECONDS',time.monotonic()-start,rr.stdout[:1800],flush=True);Path(base+'_report.json').write_text(json.dumps({'scope':'QQwholeparameterbase,allinputdenominatorsandell²-1saturated','case':case,'status':'PASS'if okay else'FAILED','returncode':rr.returncode,'elapsed_seconds':time.monotonic()-start},indent=2)+'\n')
except subprocess.TimeoutExpired as ex:
 Path(base+'.out').write_bytes(ex.stdout or b'');Path(base+'.err').write_bytes(ex.stderr or b'');print('F0_GLOBAL_REPLAY_TIMEOUT',case,flush=True)
