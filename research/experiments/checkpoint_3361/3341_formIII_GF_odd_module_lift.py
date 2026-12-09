from pathlib import Path
import json,gzip,time,os,subprocess
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();d=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());raw=json.loads(gzip.decompress(Path('work/3326_formIII_primitive_sparse_kernel.data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');pf=[fmpq_mpoly(p,ctx)for p in raw['pf']];rows=[]
for p in pf:
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(tuple(map(int,m[:12])),{})[int(m[-1])]=c
 rr={}
 for m,co in dd.items():rr[m]=fmpq_poly([co.get(i,0)for i in range(max(co)+1)])
 # All parameter contents removed here are tracked explicitly; no exhaustion inferred.
 gg=fmpq_poly([])
 for co in rr.values():gg=gg.gcd(co)
 if gg:
  for m,co in rr.items():q,r=divmod(co,gg);assert not r;rr[m]=q
 rows.append(rr)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for parity in [-1]:
 ids=[i for i,sg in enumerate(d['pf_parity'])if sg==parity];cnt={}
 for i in ids:
  for m in rows[i]:cnt[m]=cnt.get(m,0)+1
 mons=sorted(cnt,key=lambda m:(cnt[m],m));vectors=[];prime=1000000007
 def pser(p):return '+'.join(str(int(c.numerator)*pow(int(c.denominator),-1,prime)%prime)+('*ell^'+str(k)if k else'')for k,c in enumerate(p)if c)or'0'
 for i in ids:vectors.append('['+','.join(pser(rows[i][m])if m in rows[i]else'0'for m in mons)+']')
 code='ring R='+str(prime)+',(ell),(c,dp);short=0;option(redSB);module M='+','.join(vectors)+';matrix T;module G=liftstd(M,T);print("MODULE_SIZE "+string(size(G)));int i;int md=0;for(i=1;i<=ncols(G);i++){if(deg(G[i])>md){md=deg(G[i]);}}print("MODULE_MAXDEG "+string(md));print("SOURCE_LIFT_ZERO "+string(size(M*T-G)));int j;intvec ee;for(i=1;i<=ncols(G);i++){ee=leadexp(G[i]);print("LEAD "+string(i)+" "+string(ee[size(ee)])+" "+string(G[i][ee[size(ee)]]));for(j=1;j<=nrows(G);j++){if(G[i][j]!=0){print("GCO "+string(i)+" "+string(j)+" "+string(G[i][j]));}}}for(i=1;i<=nrows(T);i++){for(j=1;j<=ncols(T);j++){if(T[i,j]!=0){print("TCO "+string(i)+" "+string(j)+" "+string(T[i,j]));}}}quit;\n';name='work/3341_GF_lift_parity_'+str(parity);Path(name+'.sing').write_text(code);print('PARITY_MODULE_START',parity,len(ids),len(mons),'bytes',len(code),time.monotonic()-st,flush=True)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=90)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT90\n');rec={'parity':parity,'status':'TIMEOUT_NO_CONCLUSION','limit':90}
 else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);rec={'parity':parity,'status':'GF_PARAMETER_MODULE_DISCOVERY_NOT_QQ_PROOF','returncode':out.returncode,'summary':[l for l in out.stdout.splitlines()if l.startswith('MODULE_')],'errors':[l[:100]for l in out.stdout.splitlines()if l.lstrip().startswith('?')]}
 reports.append(rec);Path('work/3341_formIII_GF_odd_module_lift.json').write_text(json.dumps({'status':'BOUNDED_PARITY_MODULE_CAS_DISCOVERY_NOT_GLOBAL_NECESSITY','results':reports,'seconds':time.monotonic()-st},indent=2)+'\n');print('PARITY_MODULE_RESULT',rec,time.monotonic()-st,flush=True)
