import sys,json,re
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);remaining=[0,3,4,5,6,7,10,11];NN=N[:,remaining];native=native_pfaffians(NN,(t,),());P=native['SS']
def fmt(p):return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',str(p).replace('**','^'))
text='ring r=(0,t),('+','.join('v'+str(j)for j in range(8))+',h),dp;\nideal I='+','.join(fmt(p)for ix,p in native['sources'])+',h*('+fmt(P)+')-1;\nideal G=slimgb(I);ideal RED=reduce(I,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)!=0){print("BZERO_BOUNDARY_NOT_UNIT");print(dim(G));ERROR("Boundarynotexcluded");}print("GENERIC_BINARY_ALL_CHARACTER_B_ZERO_BOUNDARY_EMPTY_QQ_FUNCTION_FIELD_PASS");quit;\n';Path('work/2352_binary_generic_Bzero_boundary.sing').write_text(text);print('BZERO_ORIGINAL_INPUT_BYTES',len(text),flush=True)
try:
 r=replay(text,'binary_generic_Bzero_boundary','scalar_quarter_Kronecker_samples_discovery','GENERIC_BINARY_ALL_CHARACTER_B_ZERO_BOUNDARY_EMPTY_QQ_FUNCTION_FIELD_PASS',timeout=55,return_stdout=True);print(r['stdout'],flush=True)
except Exception as e:r={'status':'UNRESOLVED','reason':type(e).__name__+':'+str(e)[-4000:]};print(r,flush=True)
Path('work/2352_binary_generic_Bzero_boundary.json').write_text(json.dumps(r,indent=2)+'\n')
