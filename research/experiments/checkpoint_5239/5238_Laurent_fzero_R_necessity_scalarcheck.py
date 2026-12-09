from pathlib import Path
import json,sympy as S,time,os,subprocess,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();H,y,C,f,I=S.symbols('H y C f I');data=json.load(open('work/5225_Laurent_Phi_reduction.json'));source=json.load(open('work/5214_Sunit_Laurent_model_equations.json'));Q=S.sympify(data['Q']).subs(f,0);P=S.sympify(source['P']).subs(f,0);R=8*C*H**4*(H**3-1)+16*H**8-10*H**7*y+H**6*y*y+6*H**5-H*H;Gamma=-(H*(H-y)**2-8)*(8*H**6-8*H**5*y+H**4*y*y+40*H**3-6*H*H*y+1);dom=S.QQ.frac_field(H,y)
def rem(q):return S.Poly(q,C,domain=dom).rem(S.Poly(Q,C,domain=dom)).as_expr()
ctx=fmpq_mpoly_ctx.get(('H','I','y'));hh,ii,yy=ctx.gens()
def encode(q):
 n,d=S.fraction(S.cancel(q));dd=S.Poly(d,H,y);assert len(dd.terms())==1;es,co=dd.terms()[0];assert es[1]==0
 out=fmpq_mpoly(str(S.expand(n)).replace('**','^'),ctx)*ii**es[0]/__import__('flint').fmpq(str(co));return str(out)
vec=lambda q:[encode(S.Poly(q,C).coeff_monomial(C**e))for e in[0,1]]
sources=[vec(S.sympify(q).subs(f,0))for q in data['Phi_remainders']];sources+=[[str(Gamma),'0'],['0',str(Gamma)],[str(H*I-1),'0'],['0',str(H*I-1)]]
sources=[[str(fmpq_mpoly(v.replace('**','^'),ctx))for v in row]for row in sources];target=vec(rem(P*R));base=Path('work/5238_Laurent_fzero_R_module')
base.with_suffix('.json').write_text(json.dumps({'variables':['H','I','y'],'sources':sources,'target':target,'P':str(P),'R':str(R),'Q':str(Q)},indent=2)+'\n')
vstr=lambda row:'['+','.join(row)+']';script='ring rr=0,(H,I,y),dp;\nshort=0;\nmodule II='+',\n'.join(vstr(q)for q in sources)+';\nmodule TARGET='+vstr(target)+';\nprint("FZERO_R_UNIT_TARGET_BEGIN");\nmatrix TT=lift(II,TARGET);\nint passes=0;\nfor(int row=1;row<=2;row++){poly ck=0;for(int col=1;col<=ncols(II);col++){ck=ck+II[row,col]*TT[col,1];}poly aim=0;if(row<=nrows(TARGET)){aim=TARGET[row,1];}if(ck==aim){passes++;}}\nprint("EXACT_COMPONENTS_PASS "+string(passes));\nif(passes==2){for(int col=1;col<=nrows(TT);col++){print("COEF "+string(col)+" "+string(TT[col,1]));}}\nquit;\n';base.with_suffix('.sing').write_text(script)
env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu:/workspace/as4/work/msolve_runtime/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4/work/singular_runtime/root/usr/lib/x86_64-linux-gnu/singular/MOD',SINGULARPATH='/workspace/as4/work/singular_runtime/root/usr/share/singular/LIB')
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
try:
 r=subprocess.run(['work/singular_runtime/root/usr/bin/Singular','-q',str(base.with_suffix('.sing'))],env=env,capture_output=True,text=True,timeout=45,preexec_fn=limit);base.with_suffix('.stdout').write_text(r.stdout);base.with_suffix('.stderr').write_text(r.stderr);print('FZERO_R_MODULE_EXIT',r.returncode,time.monotonic()-st,r.stdout[:650],r.stderr[-200:],flush=True)
except subprocess.TimeoutExpired as ex:
 base.with_suffix('.stdout').write_bytes(ex.stdout or b'');base.with_suffix('.stderr').write_bytes(ex.stderr or b'');print('FZERO_R_MODULE_TIMEOUT45',time.monotonic()-st,flush=True)
