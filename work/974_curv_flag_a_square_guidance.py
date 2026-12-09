import sys,os,subprocess,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_square_growth_front import square_growth_front
D=build_model(True,'curv3_flag_a');S=D['matrix'][:6,:6];Q=s.zeros(6);v=D['symbols'];h=s.Symbol('h')
for i in range(6):
 for j in range(i+1,6):
  a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-D['pfaffian'].as_expr()*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
case=square_growth_front(D)['cases'][2];su={v[j]:co for j,co in case['substitutions'].items()};targets=(D['matrix'][6:,:6]*Q[:,5]).subs(su,simultaneous=True).applyfunc(s.expand)
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
p=Path('work/971_nonreduced_front_scan/curv3_flag_a_front2_basis.txt');script='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal G=std(ideal('+p.read_text().strip()+'));ideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);print("NONZERO_COUNT");size(RED);write("work/974_curv_flag_a_square_remainders.txt",string(RED));print("GUIDANCE_COMPLETED");quit;\n';path=Path('work/974_curv_flag_a_square_guidance.sing');path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=30);print(result.stdout.strip(),result.stderr.strip(),flush=True);Path('work/974_curv_flag_a_square_targets.json').write_text(json.dumps(list(map(str,targets)),indent=2)+'\n')
