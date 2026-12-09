from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
import sympy as S
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks
from exact_polynomial_span import certify_polynomial_span
st=time.monotonic();data=json.load(open('work/5193_Sunit_original_setup.json'));R,*gg=ring(','.join(data['variables']),S.QQ);A,H,C,D,f,j,p,w,x,y=gg
Q=[R.from_expr(S.sympify(q.replace('^','**')))for q in data['sources'][:15]]
target=A-2*H*y+4*H*H+2*D
for d in[0,2,4]:
 keys=[(i,a,b)for i in range(15)for a in range(d+1)for b in range(d+1-a)];src=[Q[i]*x**a*y**b for i,a,b in keys]
 mem,blocks=modular_members_by_blocks(src,[target],65537);print('EASY_QQ_RELATION_DEG',d,bool(mem),time.monotonic()-st,flush=True)
 if mem:
  cert=certify_polynomial_span(src,[target],max_primes=6);Path('work/5195_Sunit_easy_QQ_relation.json').write_text(json.dumps({'status':'PASS_EXACT_QQ_SUNIT_A_MINUS_2HY_PLUS_4H2_PLUS_2D','source_keys':keys,'certificate':cert},indent=2)+'\n');print('PASS_QQ_LINEAR_Q15_COMBINATION',time.monotonic()-st,flush=True);break
