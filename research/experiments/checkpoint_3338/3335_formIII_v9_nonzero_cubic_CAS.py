from pathlib import Path
import json,gzip,time,os,subprocess,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();D=json.loads(gzip.decompress(Path('work/3326_formIII_primitive_sparse_kernel.data.json.gz').read_bytes()));pf=[fmpq_mpoly(p,ctx)for p in D['pf']];P=fmpq_mpoly(D['P'],ctx);ixs=list(itertools.combinations(range(12),8));border=[p for ix,p in zip(ixs,pf)if ix[:6]==tuple(range(6))];cub=[]
for i in [224,305,298,307,140]:q,r=divmod(pf[i],g[9]);assert not r;cub.append(q)
prime=32003
# Group compact coefficients, normalize each in QQ(ell) before finite-field conversion.
def ser(p):
 terms=[]
 for m,c in p.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  if co:terms.append(str(co)+''.join('*v'+str(j)+('^'+str(int(m[j]))if m[j]!=1 else'')for j in range(12)if m[j])+('*ell'+('^'+str(int(m[12]))if m[12]!=1 else'')if m[12]else''))
 return '+'.join(terms)or'0'
code='ring R=('+str(prime)+',ell),(hh,'+','.join('v'+str(i)for i in range(12))+'),dp;short=0;option(redSB);ideal I='+','.join(ser(p)for p in border+cub)+',v9-1,hh*('+ser(P)+')-1;ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));int i;for(i=1;i<=ncols(G);i++){print("GB "+string(G[i]));}quit;\n';name='work/3335_v9_nonzero';Path(name+'.sing').write_text(code);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';print('V9_UNIT_CUBIC_CAS_START','bytes',len(code),time.monotonic()-st,flush=True)
try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=30)
except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT30\n');rec={'status':'TIMEOUT_NO_CONCLUSION','limit':30}
else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);rec={'status':'GF_GENERIC_FIELD_DISCOVERY_NOT_QQ_OR_CLOSED_PROOF','returncode':out.returncode,'summary':[l for l in out.stdout.splitlines()if l.startswith(('DIM ','SIZE ','GB '))][:20],'errors':[l[:120]for l in out.stdout.splitlines()if l.lstrip().startswith('?')]}
rec['seconds']=time.monotonic()-st;Path('work/3335_formIII_v9_nonzero_cubic_CAS.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print('V9_UNIT_CUBIC_RESULT',rec,flush=True)
