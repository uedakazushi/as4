"""Conditional QQ ideal exploration at Q=b²+bc; quadratic necessities not yet certified."""
import sys,json,itertools,time,re
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in d['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:0,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(x,),());P=native['SS'];border=[native['pfaffian'](tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];gf=json.loads(Path('work/2563_form_II_binary_base_GF_discovery.json').read_text());proposals=sum((r['rational_proposals']for r in gf['records']),[]);assert len(gf['records'])==3;fix=lambda z:re.sub(r'(\w+)\^(\d+)',r'(\1^(\2))',str(z).replace('**','^'))
script='ring r=0,('+','.join('v'+str(j)for j in range(12))+',h),dp;\nshort=0;\npoly P='+fix(P)+';\nideal ORIGINAL='+','.join(fix(p)for p in border)+',h*P-1;\nideal PROPOSALS='+','.join(fix(p)for p in proposals)+';\nideal G=std(ORIGINAL+PROPOSALS);\nprint("CONDITIONAL_FORM_II_BASE_G_BEGIN");print(G);print("CONDITIONAL_FORM_II_BASE_G_END");print("DIMENSION");print(dim(G));print("CONDITIONAL_FORM_II_BASE_DISCOVERY_PASS");quit;\n';Path('work/2564_form_II_base_conditional_elimination.sing').write_text(script)
try:
 result=replay(script,'2564_form_II_base_conditional_elimination','scalar_quarter_Kronecker_samples_discovery','CONDITIONAL_FORM_II_BASE_DISCOVERY_PASS',timeout=90,return_stdout=True);out=result.pop('stdout');Path('work/2564_form_II_base_conditional_elimination_raw.txt').write_text(out);print(out[-10000:],flush=True);report={'status':'CONDITIONAL_QQ_GB_PROPOSALS_NOT_NECESSITIES_YET','scope':'Conditional on unproved quadratic necessities; no candidateclassification/ASclaim','replay':result,'seconds':time.monotonic()-start}
except Exception as exc:report={'status':'UNRESOLVED','reason':str(exc)[-1800:]};print(report,flush=True)
Path('work/2564_form_II_base_conditional_elimination.json').write_text(json.dumps(report,indent=2)+'\n')
