import sys,json,re,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);native=native_pfaffians(N,(t,),());P=native['SS'];v=s.symbols('v:12');T=t*t;A=T*T-25*T+36;B=T*T-23*T+40;D=3*v[1]+2*v[8];ell=-v[1]+2*v[8];lin=4*v[2]+4*(T-6)*v[9]+t*(T-6)*D;targets=[lin*v[j]for j in [1,2,8,9]]+[16*A*v[9]**2+8*t*B*v[9]*D+(T-1)*(T*T-20*T+28)*D*D,2*A*ell*ell-(T-4)*((T*T-8*T+10)*D*D+4*t*(T-8)*v[9]*D)]
def fmt(obj):return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',str(obj).replace('**','^'))
text='ring r=(0,t),('+','.join(map(str,v))+'),dp;\nideal I='+','.join(fmt(pp)for ix,pp in native['sources'])+';\npoly P='+fmt(P)+';\nideal TARGET='+','.join('P*('+fmt(s.expand(q))+')'for q in targets)+';\noption(redSB);degBound=5;matrix TT;ideal G=liftstd(I,TT);print("TRUNCATED_ORIGINAL_PF_GB_READY");print(ncols(G));matrix MI=I;matrix MG=G;matrix CHECK=MI*TT-MG;for(int j=1;j<=ncols(CHECK);j++){if(CHECK[1,j]!=0){ERROR("Originalsourcewitness");}}ideal RED=reduce(TARGET,G);for(j=1;j<=ncols(RED);j++){if(RED[j]!=0){print("NONZERO_TRUNCATED_TARGET");print(j);ERROR("Notprovedatdegree5");}}print("GENERIC_BINARY_SIX_PURE_B_QUADRATIC_NECESSITY_QQ_FUNCTION_FIELD_PASS");quit;\n';Path('work/2350_binary_generic_pureB_necessity.sing').write_text(text);print('ORIGINAL_INPUT_BYTES',len(text),'495PFS','6TARGETS',flush=True)
try:
 rr=replay(text,'binary_generic_pureB_degree5','scalar_quarter_Kronecker_samples_discovery','GENERIC_BINARY_SIX_PURE_B_QUADRATIC_NECESSITY_QQ_FUNCTION_FIELD_PASS',timeout=65,return_stdout=True);print(rr['stdout'],flush=True)
except Exception as e:rr={'status':'UNRESOLVED','reason':type(e).__name__+':'+str(e)[-4000:]};print(rr,flush=True)
Path('work/2350_binary_generic_pureB_necessity.json').write_text(json.dumps(rr,indent=2)+'\n')
