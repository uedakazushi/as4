import sys,json,os,subprocess,resource,time
from pathlib import Path
sys.path.insert(0,'code')
mode=sys.argv[1];base='work/1879_toric_'+mode
if mode=='QQ':
 from scalar_quarter_nonreduced_211_cas import replay
 try:
  rr=replay(Path('work/1878_toric_top_K.sing').read_text(),'toric_open','scalar_quarter_three_mixed_toric_discovery','TORIC_TOP_K_UNIT_PASS',timeout=180);record={'strict_QQ_unit':rr};print('TORIC_QQ_UNIT_PASS',flush=True)
 except Exception as e:record={'unresolved':type(e).__name__+':'+str(e)[-180:]};print('TORIC_QQ_UNRESOLVED',type(e).__name__,flush=True)
else:
 from flint import fmpq_mpoly_ctx
 from exact_msolve_input import parse_expanded_integer_polynomial,write_native_msolve_input
 if mode=='SAT':inputfile='work/1878_toric_f4sat.in'
 else:
  src=Path('work/1878_toric_top_K.sing').read_text();names=src.split('ring TOR=0,(')[1].split('),dp;')[0].split(',');ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');pp=[ctx.from_dict(parse_expanded_integer_polynomial(p,names)) for p in src.split('ideal I=',1)[1].split(';',1)[0].split(',')];write_native_msolve_input(base+'.in',names,pp,469762049);inputfile=base+'.in'
 env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-msolve/root/usr/lib/x86_64-linux-gnu:/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu');start=time.monotonic()
 def limit():resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
 with open(base+'.stdout','w') as out,open(base+'.stderr','w') as err:
  try:
   rr=subprocess.run(['/workspace/as4-msolve/root/usr/bin/msolve','-f',inputfile,'-o',base+'.out','-t','1','-v','2','-g','2','-l','2','-c','0']+(['-S'] if mode=='SAT' else []),env=env,stdout=out,stderr=err,timeout=180,preexec_fn=limit);record={'returncode':rr.returncode}
  except subprocess.TimeoutExpired:record={'timeout_seconds':180}
 record.update({'seconds':time.monotonic()-start,'scope':'Finite field discovery ONLY,no QQ theorem.'});print('TORIC_GF_DONE',mode,record,flush=True)
 if Path(base+'.out').exists():print(Path(base+'.out').read_text()[-1800:],flush=True)
Path(base+'.json').write_text(json.dumps(record,indent=2)+'\n')
