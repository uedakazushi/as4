import sys,os,subprocess;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_flag_axis_eps1');v=D['symbols'];h=s.Symbol('h');S=D['matrix'][:6,:6];Q=s.zeros(6)
for i in range(6):
 for j in range(i+1,6):
  a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-D['pfaffian'].as_expr()*s.eye(6)).applyfunc(s.expand)==s.zeros(6);G=Path('work/958_simple3_flag_axis_eps1_basis.txt').read_text().strip();targets=(D['matrix'][6:,:6]*Q[:,5]).subs({v[0]:0,v[8]:0,v[9]:0,v[5]:-2*v[4]},simultaneous=True).applyfunc(s.expand)
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
p=Path('work/1036_simple_axis_radical_square_guidance.sing');p.write_text('ring r=0,('+','.join(map(str,v))+',h),dp;ideal J='+G+',v0,v8,v9,2*v4+v5;ideal G=slimgb(J);ideal T='+','.join(fmt(pp)for pp in targets)+';ideal R=reduce(T,G);print("NONZERO");size(R);write("/workspace/as4/work/1036_simple_axis_radical_remainders.txt",string(R));write("/workspace/as4/work/1036_simple_axis_radical_basis.txt",string(G));print("DONE");quit;\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,text=True,capture_output=True,timeout=30);print(r.stdout);print('STDERR',r.stderr,'RC',r.returncode)
