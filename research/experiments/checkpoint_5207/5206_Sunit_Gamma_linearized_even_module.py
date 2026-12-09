from pathlib import Path
import json,os,subprocess,resource,time,sympy as S
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));A,H,C,D,f,j,p,w,x,y=S.symbols('A H C D f j p w x y');sub={D:-H*C,w:A*H+A*y/2-H*C*y-3};data={'Q':[str(S.expand(S.sympify(q.replace('^','**')).subs(sub,simultaneous=True)))for q in data['sources'][:15]],'P':str(S.expand(S.sympify(data['P'].replace('^','**')).subs(sub,simultaneous=True)))};variables=[f,j,p];mons=[(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2),(0,0,0)];even=[];indices=[]
for i,text in enumerate(data['Q']):
 q=S.Poly(S.sympify(text),*variables)
 if set(q.monoms()).issubset(mons)and not q.is_zero:even.append([q.coeff_monomial(m)for m in mons]);indices.append(i)
for i,text in enumerate(data['Q']):
 q=S.Poly(S.sympify(text),*variables)
 if set(q.monoms()).issubset([(1,0,0),(0,1,0),(0,0,1)])and not q.is_zero:
  for k,v in enumerate(variables):
   qq=S.Poly(q.as_expr()*v,*variables);even.append([qq.coeff_monomial(m)for m in mons]);indices.append([i,k])
Gamma=8*x**3-x*x*y*y-70*x*y+8*y**3+343
for k in range(7):
 even.append([Gamma if j==k else S.Integer(0)for j in range(7)]);indices.append(['Gamma',k])
PP=S.Poly(S.sympify(data['P']),*variables);assert set(PP.monoms()).issubset(mons);T=[S.expand((A-2*H*y+4*H*H-2*H*C)*PP.coeff_monomial(m))for m in mons]
from flint import fmpq_mpoly,fmpq_mpoly_ctx
ctx=fmpq_mpoly_ctx.get(('A','H','C','x','y'))
fmt=lambda q:str(fmpq_mpoly(S.sstr(S.expand(q)).replace('**','^'),ctx));vec=lambda q:'['+','.join(fmt(v)for v in q)+']'
base=Path('work/5206_Sunit_AD_even_Hcubic_lift');script='ring rr=0,(A,H,C,x,y),dp;\nshort=0;\nmodule II='+',\n'.join(vec(q)for q in even)+';\nmodule TARGET='+vec(T)+';\nprint("LINEARIZED_EVEN_Q_TARGET_BEGIN");\nmatrix TT=lift(II,TARGET);\nint passes=0;\nfor(int row=1;row<=7;row++){poly ck=0;for(int col=1;col<=ncols(II);col++){ck=ck+II[row,col]*TT[col,1];}if(ck==TARGET[row,1]){passes++;}}\nprint("EXACT_COMPONENTS_PASS "+string(passes));\nif(passes==7){for(int col=1;col<=nrows(TT);col++){print("COEF "+string(col)+" "+string(TT[col,1]));}}\nquit;\n';base.with_suffix('.sing').write_text(script)
Path('work/5206_Sunit_AD_even_module_sources.json').write_text(json.dumps({'source_indices':indices,'sources':[[str(q)for q in v]for v in even],'target':[str(q)for q in T]},indent=2)+'\n')
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('DONLY_LINEARIZED_EVEN_MODULE_EXIT',r.returncode,time.monotonic()-st,r.stdout[:900],r.stderr[-300:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('DONLY_LINEARIZED_EVEN_MODULE_TIMEOUT45',time.monotonic()-st,flush=True)
