from pathlib import Path
prefix=Path('work/3300_formIII_candidate_plane_restriction.py').read_text().split('polys=[')[0]
exec(compile(prefix,'original_formIII_model_adapted_coordinates','exec'))
import os,subprocess
sys.path.insert(0,'work')
from importlib import import_module
L,z,o,dec=import_module('3301_univariate_unit_space').make_space(ctx);subs[0]+=g[0]*g[-1]**4;subs[6]+=g[6]*g[-1]**4;polys=[];seen=set()
for ix,p in nn['sources']:
 q=p.compose(*subs)
 if not q:continue
 q=L(q).p;q=q/q.leading_coefficient()
 if str(q)not in seen:seen.add(str(q));polys.append(q)
PP=L(P.compose(*subs)).p;print('EIGHT_PLANE_QUOTIENT_NORMALIZED_ORIGINAL_SOURCES',len(polys),'terms',sum(len(p)for p in polys),'Pterms',len(PP),time.monotonic()-start,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';records=[]
for mode,limit in [('QQ_lambda',20),('QQ_closed_units',40)]:
 for chart in ['v10_one','v10_zero']:
  ring='ring R=(0,ell),(hh,v0,v6,v10,v11),dp;'if mode=='QQ_lambda'else'ring R=0,(hh,zz,v0,v6,v10,v11,ell),dp;';sat=''if mode=='QQ_lambda'else',zz*ell*(ell-1)*(ell+1)-1';code=ring+'short=0;option(redSB);ideal I='+','.join(str(p)for p in polys)+',hh*('+str(PP)+')-1,'+('v10-1'if chart=='v10_one'else'v10')+sat+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}ideal T=v0,v6,v11*(v11+ell*v10);int i;for(i=1;i<=3;i++){print("TARGET_REMAINDER "+string(i)+" "+string(reduce(T[i],G)));}quit;\n';name='work/3311_'+mode+'_'+chart;Path(name+'.sing').write_text(code)
  try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=limit)
  except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');r={'mode':mode,'chart':chart,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
  else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);r={'mode':mode,'chart':chart,'status':'CAS_COMPLETED_EIGHT_PLANE_HYPOTHESES_ONLY','returncode':out.returncode,'summary':[l for l in out.stdout.splitlines()if l.startswith(('DIM ','SIZE ','VDIM ','TARGET_REMAINDER '))],'errors':[l[:200]for l in out.stdout.splitlines()if l.lstrip().startswith('?')]};print('QUOTIENT_GB',out.stdout[:1300],flush=True)
  records.append(r);Path('work/3311_formIII_eight_plane_quotient.json').write_text(json.dumps({'status':'CONDITIONAL_EIGHT_PLANE_DISCOVERY_NOT_ORIGINAL_EXHAUSTION','original_restricted_normalized_source_count':len(polys),'results':records,'seconds':time.monotonic()-start},indent=2)+'\n');print('EIGHT_PLANE_CASE',r,time.monotonic()-start,flush=True)
