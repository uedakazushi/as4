from pathlib import Path
import sys,json,re,time
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);native=native_pfaffians(N[:,[0,3,4,5,6,7,10,11]],(t,),());P=native['SS']
def fmt(p):return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',str(p).replace('**','^'))
text='ring r=(0,t),('+','.join('v'+str(j)for j in range(8))+'),dp;\nideal I='+','.join(fmt(p)for ix,p in native['sources'])+';\npoly P='+fmt(P)+';\noption(redSB);degBound=4;matrix TT;ideal G=liftstd(I,TT);print("BZERO_DEGREE4_READY");print(ncols(G));matrix MI=I;matrix MG=G;matrix CHECK=MI*TT-MG;for(int j=1;j<=ncols(CHECK);j++){if(CHECK[1,j]!=0){ERROR("source");}}ideal TARGET='+','.join('P*v'+str(j)for j in range(8))+';ideal RED=reduce(TARGET,G);for(j=1;j<=ncols(RED);j++){if(RED[j]!=0){print("NOT_MEMBER");print(j);ERROR("notdegree4member");}}print("GENERIC_BINARY_BZERO_P_TIMES_EVERY_TOP_LINEAR_QQ_PASS");quit;\n';Path('work/2355_binary_Bzero_linear_span.sing').write_text(text);print('SOURCE_BYTES',len(text),flush=True)
try:
 r=replay(text,'binary_Bzero_degree4_span','scalar_quarter_Kronecker_samples_discovery','GENERIC_BINARY_BZERO_P_TIMES_EVERY_TOP_LINEAR_QQ_PASS',timeout=45,return_stdout=True);print(r['stdout'],flush=True)
except Exception as e:r={'status':'UNRESOLVED','reason':type(e).__name__+':'+str(e)[-3500:]};print(r,flush=True)
Path('work/2355_binary_Bzero_linear_span.json').write_text(json.dumps(r,indent=2)+'\n')
