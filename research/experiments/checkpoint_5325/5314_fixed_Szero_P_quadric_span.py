from pathlib import Path
import json,sys,time,itertools
import sympy as s
sys.path.insert(0,'code')
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
st=time.monotonic();data=json.load(open('work/5313_global_fixed_Szero_sources.json'));R,*vv=s.ring(data['variables'],s.QQ);A,H,C,D,w,x,y=vv;Q=[R.from_expr(s.sympify(q.replace('^','**')))for q in data['Q']];P=R.from_expr(s.sympify(data['P'].replace('^','**')))
for d in range(3):
 polys=[];keys=[]
 for k,q in enumerate(Q):
  if not q:continue
  for j in range(5):
   for aa in range(d+1):
    for bb in range(d+1-aa):polys.append(q*vv[j]*x**aa*y**bb);keys.append([k,j,aa,bb])
 mem,blocks=modular_members_by_blocks(polys,[P],65537);print('FIXED_SZERO_P_SPAN',d,bool(mem),blocks,time.monotonic()-st,flush=True)
 if mem:
  cert=certify_polynomial_span_blocks(polys,[P],max_primes=8);Path('work/5314_fixed_Szero_P_QQ_identity.json').write_text(json.dumps({'source_keys':keys,'certificate':cert,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_FULL_QQ_FIXED_SZERO_P_IN_ORIGINAL_Q_TIMES_LINEAR',time.monotonic()-st,flush=True);break
