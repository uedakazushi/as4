from pathlib import Path
import json,sys,os,subprocess,resource,time,itertools,sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();mode=sys.argv[1];prime=int(sys.argv[2]);data=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols('A H C D f j p w x y');vs=[f,j,p]
if mode=='AD':sub={A:2*H*(y-2*H-C),D:-H*C,w:H*y*y-4*H**3-2*H*(H+y)*C-3};names=('H','C','x','y');factor=H**3-y*H*H+x*H-1
else:sub={D:-H*C,w:A*H+A*y/2-H*C*y-3};names=('A','H','C','x','y');factor=A-2*H*y+4*H*H-2*H*C
ctx=fmpq_mpoly_ctx.get(names);fmt=lambda q:str(fmpq_mpoly(S.sstr(S.expand(q)).replace('**','^'),ctx));vec=lambda q:'['+','.join(fmt(v)for v in q)+']'
mons=[]
for deg in[0,2,4]:
 for a in range(deg+1):
  for b in range(deg+1-a):mons.append((a,b,deg-a-b))
monpoly=lambda es:f**es[0]*j**es[1]*p**es[2]
sources=[];keys=[]
for i,text in enumerate(data['sources'][:30]):
 qq=S.Poly(S.sympify(text.replace('^','**')).subs(sub,simultaneous=True),*vs)
 if qq.is_zero:continue
 degrees={sum(m)%2 for m in qq.monoms()};assert len(degrees)==1;par=next(iter(degrees));maxdeg=max(sum(m)for m in qq.monoms())
 for deg in range(par,5-maxdeg,2):
  for a in range(deg+1):
   for b in range(deg+1-a):
    es=(a,b,deg-a-b);q=S.Poly(qq.as_expr()*monpoly(es),*vs);assert set(q.monoms()).issubset(mons);sources.append([q.coeff_monomial(m)for m in mons]);keys.append([i,list(es)])
Gamma=8*x**3-x*x*y*y-70*x*y+8*y**3+343
for k in range(len(mons)):sources.append([Gamma if j==k else S.Integer(0)for j in range(len(mons))]);keys.append(['Gamma',k])
PP=S.Poly(S.sympify(data['P'].replace('^','**')).subs(sub,simultaneous=True),*vs);T=[S.expand(factor*PP.coeff_monomial(m))for m in mons];base=Path('work/5208_Sunit_full_even_module_'+mode+'_'+str(prime));script='ring rr='+str(prime)+',('+','.join(names)+'),dp;\nshort=0;\nmodule II='+',\n'.join(vec(q)for q in sources)+';\nmodule TARGET='+vec(T)+';\nprint("FULL_EVEN_MODULE_BEGIN");\n'
if prime:script+='module GG=std(II);\nmodule REM=reduce(TARGET,GG);\nprint("BASIS_SIZE "+string(size(GG)));\nprint("TARGET_REMAINDER "+string(REM));\n'
else:script+='matrix TT=lift(II,TARGET);\nint passes=0;\nfor(int row=1;row<='+str(len(mons))+';row++){poly ck=0;for(int col=1;col<=ncols(II);col++){ck=ck+II[row,col]*TT[col,1];}if(ck==TARGET[row,1]){passes++;}}\nprint("EXACT_COMPONENTS_PASS "+string(passes));\nif(passes=='+str(len(mons))+'){for(int col=1;col<=nrows(TT);col++){print("COEF "+string(col)+" "+string(TT[col,1]));}}\n'
script+='quit;\n';base.with_suffix('.sing').write_text(script)
base.with_suffix('.json').write_text(json.dumps({'mode':mode,'variables':names,'basis':mons,'source_keys':keys,'sources':[[str(q)for q in v]for v in sources],'target':[str(q)for q in T]},indent=2)+'\n');print('FULL_EVEN_MODULE_SOURCES_READY',mode,prime,len(sources),len(mons),time.monotonic()-st,flush=True)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('FULL_EVEN_MODULE_EXIT',mode,prime,r.returncode,time.monotonic()-st,r.stdout[:1300],r.stderr[-300:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('FULL_EVEN_MODULE_TIMEOUT45',mode,prime,time.monotonic()-st,flush=True)
