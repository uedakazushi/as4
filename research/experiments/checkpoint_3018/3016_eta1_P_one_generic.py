from pathlib import Path
prefix=Path('work/2994_DLC_localized_zero_module.py').read_text().split("with gzip.open('work/2992_iterated_cubic.binary.gz'")[0]
exec(compile(prefix,'native_tools','exec'))
newctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi']),ordering='lex');ng=newctx.gens();unit_factors=(ng[-1],ng[-1]-2,ng[-1]+2,2*ng[-1]+5)
def specialize(p):
 d={}
 for m,c in p.to_dict().items():
  mon=m[:12]+(m[-2],);d[mon]=d.get(mon,fmpq(0))+c
 p=newctx.from_dict(d)
 if not p:return p
 for F in unit_factors:
  while p.total_degree()>0:
   q,r=divmod(p,F)
   if r:break
   p=q
 return p/p.leading_coefficient()
necessary=[];seen=set()
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as stream:
 h=pickle.load(stream)
 for i in range(h['basis_count']):
  packed,x,e,loc=pickle.load(stream);p=specialize(codec.unpack_polynomial(packed,ctx))
  if p and str(p)not in seen:necessary.append(p);seen.add(str(p))
 assert pickle.load(stream)['roundtrips_exact']
for ix,p in nn['sources']:
 if ix[:6]==tuple(range(6)):
  p=specialize(p)
  if p and str(p)not in seen:necessary.append(p);seen.add(str(p))
# Scaling P by known base units and nonzero rationals preserves P nonvanishing.
P=specialize(nn['SS']);names=['v'+str(j)for j in range(12)]+['xi']
def ser(p):return '+'.join('('+str(c)+')'+''.join('*'+v+('^'+str(e)if e!=1 else'')for v,e in zip(names,m)if e)for m,c in p.to_dict().items())or'0'
rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text());targets=[]
def param(expr):return newctx.from_dict({(0,)*12+(m[0],):fmpq(str(c))for m,c in s.Poly(expr,xi,domain=s.QQ).terms()})
for j in [1,2,3,4,5,6,7,8,10,0]:
 expr=s.expand(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs({rho:xi+2*t,eta:1}));form=ng[j]-param(s.diff(expr,t))*ng[9]-param(expr.subs(t,0))*ng[11];targets.append((str(j),form))
targets.append(('quadratic',ng[9]**2+ng[-1]*ng[9]*ng[11]+ng[11]**2))
source='ring R=(0,xi),('+','.join(names[:-1])+'),dp;short=0;ideal J='+','.join(ser(p)for p in necessary)+',('+ser(P)+')-1;print("ETA1_P_ONE49_INPUT_READY");ideal G=slimgb(J);print("ETA1_P_ONE49_GB_COMPLETE");print(ncols(G));print(dim(G));'
for label,p in targets:source+='print("ETA1_TARGET_'+label+'");print(reduce('+ser(p)+',G));'
source+='quit;\n';path=Path('work/3016_eta1_49_cubic_candidate_open.sing');path.write_text(source);print('ETA1_P_ONE49_SOURCE_READY',len(necessary),sum(len(p)for p in necessary),path.stat().st_size,time.monotonic()-start,flush=True)
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=cas_env,text=True,capture_output=True,timeout=90);valid=rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());completed=valid and'ETA1_P_ONE49_GB_COMPLETE'in rr.stdout.splitlines();out={'status':'EXACT_ETA1_P_ONE49_CANDIDATE_GB_COMPLETE'if completed else'CAS_FAILURE_OR_INCOMPLETE','returncode':rr.returncode,'stdout':rr.stdout,'stderr':rr.stderr,'seconds':time.monotonic()-start};print(out,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_GENERIC_ETA1_P_ONE_COVERAGE_RESULT','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print(out,flush=True)
Path('work/3016_eta1_49_cubic_candidate_open.json').write_text(json.dumps(out,indent=2)+'\n')
