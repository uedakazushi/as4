import sys,json,os,subprocess,time,resource
from pathlib import Path
sys.path.insert(0,'code')
mode=sys.argv[1]
if mode=='QQ':
 from scalar_quarter_nonreduced_211_cas import replay
 src=Path('work/1875_invariant_top_K.sing').read_text();print('INVARIANT_QQ_START',flush=True)
 try:r=replay(src,'invariant_open','scalar_quarter_three_mixed_invariant_discovery','INVARIANT_TOP_K_UNIT_PASS',timeout=180);Path('work/1876_invariant_QQ_result.json').write_text(json.dumps(r,indent=2)+'\n');print('INVARIANT_QQ_UNIT_PASS',flush=True)
 except Exception as e:Path('work/1876_invariant_QQ_result.json').write_text(json.dumps({'unresolved':type(e).__name__+':'+str(e)[-200:],'scope':'No exclusion theorem.'},indent=2)+'\n');print('INVARIANT_QQ_UNRESOLVED',type(e).__name__,flush=True)
else:
 env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
 with open('work/1876_invariant_GF.stdout','w') as out,open('work/1876_invariant_GF.stderr','w') as err:
  try:
   rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f','work/1875_invariant_f4sat.in','-o','work/1876_invariant_GF.out','-t','1','-v','2','-g','2','-l','2','-c','0','-S'],env=env,stdout=out,stderr=err,timeout=180,preexec_fn=limit);r={'returncode':rr.returncode}
  except subprocess.TimeoutExpired:r={'timeout_seconds':180}
 r.update({'seconds':time.monotonic()-start,'scope':'Finite field saturation discovery ONLY,no QQ exclusion theorem.'});Path('work/1876_invariant_GF_result.json').write_text(json.dumps(r,indent=2)+'\n');print('INVARIANT_GF_RESULT',r,flush=True)
 if Path('work/1876_invariant_GF.out').exists():print(Path('work/1876_invariant_GF.out').read_text()[-2000:],flush=True)
