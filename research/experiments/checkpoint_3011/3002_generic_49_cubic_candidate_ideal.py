from pathlib import Path
prefix=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(prefix,'native_localized_tools','exec'))
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 h=pickle.load(st);cubics=[]
 for i in range(h['basis_count']):
  packed,x,e,loc=pickle.load(st);cubics.append(codec.unpack_polynomial(packed,ctx))
 assert pickle.load(st)['roundtrips_exact']
necessary=cubics+[p for ix,p in nn['sources']if ix[:6]==tuple(range(6))];assert len(necessary)==64
names=['v'+str(j)for j in range(11)]
def ser(p):
 packed=codec.pack_polynomial(p);den,dim,width,exps,nums=packed;assert width==1;terms=[]
 for i,c in enumerate(nums):
  mon=exps[i*14:(i+1)*14];terms.append('('+str(c)+')'+''.join('*'+name+('^'+str(e)if e!=1 else'')for name,e in zip(names,mon[:11])if e)+('*xi'+('^'+str(mon[-2])if mon[-2]!=1 else'')if mon[-2]else'')+('*eta'+('^'+str(mon[-1])if mon[-1]!=1 else'')if mon[-1]else''))
 return '+'.join(terms)or'0'
# Every polynomial is rescaled only by a nonzero rational common denominator.
P=nn['SS'];source='ring R=(0,xi,eta),(hh,'+','.join(names)+'),dp;short=0;option(redSB);ideal J='+','.join(ser(p)for p in necessary)+',hh*('+ser(P)+')-1;print("GENERIC49_INPUT_READY");ideal G=slimgb(J);print("GENERIC49_GB_COMPLETE");print(ncols(G));print(dim(G));print(G);quit;\n';path=Path('work/3002_generic_49_candidate_ideal.sing');path.write_text(source);print('GENERIC49_SOURCE_READY',path.stat().st_size,len(necessary),time.monotonic()-start,flush=True)
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=cas_env,text=True,capture_output=True,timeout=120);valid=rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());completed=valid and'GENERIC49_GB_COMPLETE'in rr.stdout.splitlines();out={'status':'EXACT_GENERIC49_GB_COMPLETE'if completed else'CAS_FAILURE_OR_INCOMPLETE','returncode':rr.returncode,'stdout':rr.stdout,'stderr':rr.stderr,'seconds':time.monotonic()-start};print(out['status'],rr.stdout[:1000],out['seconds'],flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_GENERIC_COVERAGE_RESULT','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print(out['status'],out['seconds'],flush=True)
Path('work/3002_generic_49_candidate_ideal.json').write_text(json.dumps(out,indent=2)+'\n')
