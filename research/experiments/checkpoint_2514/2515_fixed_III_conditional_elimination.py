"""Conditional exact elimination using UNPROVED rational quadratic proposals."""
import sys,json,itertools,time,re,argparse
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
parser=argparse.ArgumentParser();parser.add_argument('--lambda-value',type=int,required=True);args=parser.parse_args();lambda_value=args.lambda_value;tag='2515_fixed_III_lambda_'+str(lambda_value);start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:lambda_value,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());P=str(native['SS']);border=[native['pfaffian'](tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];proposals=json.loads(Path('work/2512_fixed_III_lambda_'+str(lambda_value)+'.json').read_text())['rational_proposals'];fix=lambda z:re.sub(r'(\w+)\^(\d+)',r'(\1^(\2))',str(z).replace('**','^'))
script='ring r=0,('+','.join('v'+str(j)for j in range(12))+',h),dp;\npoly P='+fix(P)+';\nideal ORIGINAL='+','.join(fix(q)for q in border)+',h*P-1;\nideal PROPOSALS='+','.join(fix(q)for q in proposals)+';\nideal G=std(ORIGINAL+PROPOSALS);\nprint("CONDITIONAL_FIXED_III_G_BEGIN");print(G);print("CONDITIONAL_FIXED_III_G_END");print("DIMENSION");print(dim(G));print("FIXED_III_CONDITIONAL_QQ_PROPOSALS_PASS");quit;\n';Path('work/'+tag+'.sing').write_text(script)
try:
 out=replay(script,tag,'scalar_quarter_Kronecker_samples_discovery','FIXED_III_CONDITIONAL_QQ_PROPOSALS_PASS',timeout=120,return_stdout=True);print(out['stdout'],flush=True);report={'scope':'CONDITIONAL on unprovedQQnecessityproposals; not candidateclassification/AS proof','status':'CONDITIONAL_PASS','replay':out}
except Exception as exc:report={'status':'UNRESOLVED','reason':str(exc)[-1800:]};print(report,flush=True)
Path('work/'+tag+'.json').write_text(json.dumps(report,indent=2)+'\n')
