from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_formIII_univariate_module_coefficients','exec'))
from flint import fmpq_mpoly_ctx
pc=fmpq_mpoly_ctx.get(('ell',),ordering='lex');rows=[];allmons=set()
for ix,p in nn['sources']:
 d={}
 for m,c in p.to_dict().items():d.setdefault(tuple(map(int,m[:12])),{})[(int(m[-1]),)]=c
 rows.append(d);allmons.update(d)
mons=sorted(allmons);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for prime,limit in [(32003,30),(0,45)]:
 vectors=[]
 for d in rows:
  terms=[]
  for m in mons:
   co=d.get(m,{})
   if prime:co={e:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for e,c in co.items()}
   terms.append(str(pc.from_dict(co))if co else'0')
  vectors.append('['+','.join(terms)+']')
 code='ring R='+str(prime)+',(ell),(c,dp);short=0;option(redSB);module M='+','.join(vectors)+';module G=std(M);print("MODULE_GB_SIZE "+string(size(G)));int i;int md=0;for(i=1;i<=ncols(G);i++){if(deg(G[i])>md){md=deg(G[i]);}}print("MODULE_GB_MAXDEG "+string(md));quit;\n';name='work/3317_univariate_module_'+str(prime);Path(name+'.sing').write_text(code);print('UNIVARIATE_MODULE_CAS_START',prime,'rank_bound',len(mons),'inputbytes',len(code),time.monotonic()-start,flush=True)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=limit)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');rec={'characteristic':prime,'status':'TIMEOUT_NO_CONCLUSION','limit':limit};reports.append(rec);print('UNIVARIATE_MODULE_TIMEOUT',rec,time.monotonic()-start,flush=True);break
 else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);rec={'characteristic':prime,'status':'CAS_MODULE_BASIS_DISCOVERY_ONLY','returncode':out.returncode,'summary':[l for l in out.stdout.splitlines()if l.startswith('MODULE_')],'errors':[l[:200]for l in out.stdout.splitlines()if l.lstrip().startswith('?')]};reports.append(rec);print('UNIVARIATE_MODULE_RESULT',rec,time.monotonic()-start,flush=True)
Path('work/3317_formIII_univariate_quartic_module_CAS.json').write_text(json.dumps({'status':'UNIVARIATE_COEFFICIENT_MODULE_DISCOVERY_NOT_CLOSED_EXHAUSTION','compact_quartic_component_count':len(mons),'source_count':495,'results':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
