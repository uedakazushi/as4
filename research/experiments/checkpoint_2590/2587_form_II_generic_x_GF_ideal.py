"""Bounded GF(x) original Schur ideal discovery; no characteristic-zero proof claim."""
import sys,json,itertools,time,re
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({y:0,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(x,),());border=[native['pfaffian'](tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];fix=lambda z:re.sub(r'(\w+)\^(\d+)',r'(\1^(\2))',str(z).replace('**','^'))
script='ring r=(1009,x),('+','.join('v'+str(j)for j in range(12))+',h),dp;\nshort=0;\npoly P='+fix(native['SS'])+';\nideal ORIGINAL='+','.join(fix(p)for p in border)+',h*P-1;\nideal G=std(ORIGINAL);\nprint("GENERIC_GF_IDEAL_SIZE");print(size(G));\nfor(int j=1;j<=size(G)&&j<=10;j++){print(G[j]);}\nprint("GENERIC_FORM_II_GF_IDEAL_PASS");quit;\n';tag='2587_form_II_generic_x_GF_ideal';Path('work/'+tag+'.sing').write_text(script)
try:
 r=replay(script,tag,'scalar_quarter_Kronecker_samples_discovery','GENERIC_FORM_II_GF_IDEAL_PASS',timeout=90,return_stdout=True);out=r.pop('stdout');Path('work/'+tag+'_raw.txt').write_text(out);report={'status':'GF_ONLY_GENERIC_ORIGINAL_IDEAL_COMPUTED','scope':'OnlyGF1009(x) originalPf15+hP−1, no QQ/globalclaim','replay':r,'seconds':time.monotonic()-start};print(out[-5000:],flush=True)
except Exception as e:report={'status':'UNRESOLVED_BOUNDED_GENERIC_GF_IDEAL','reason':str(e)[-1500:],'seconds':time.monotonic()-start};print(report,flush=True)
Path('work/'+tag+'.json').write_text(json.dumps(report,indent=2)+'\n')
