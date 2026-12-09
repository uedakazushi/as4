import sys,json,os,subprocess
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
reports=[]
for name in('simple3_flag_axis_eps1','simple3_flag_edge_eps0'):
 D=build_model(True,name);C=D['matrix'];S=C[:6,:6];v=D['symbols'];h=s.Symbol('h');Q=s.zeros(6)
 for i in range(6):
  for j in range(i+1,6):
   a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
 assert(S*Q-D['pfaffian'].as_expr()*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
 targets=(C[6:,:6]*Q[:,5]).applyfunc(s.expand)
 def fmt(pp):
  terms=[]
  for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
   word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
  return '+'.join(terms).replace('+-','-')or'0'
 G=Path('work/958_'+name+'_basis.txt').read_text().strip();script='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal G='+G+';ideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);print("NONZERO_COUNT");size(RED);write("work/960_'+name+'_remainders.txt",string(RED));for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){print(j);print(size(RED[j]));}}print("SQUARE_FRONT_GUIDANCE_COMPLETED");quit;\n';p=Path('work/960_'+name+'.sing');p.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],text=True,capture_output=True,env=env,timeout=30);print(name,result.stdout.strip(),result.stderr.strip(),flush=True);reports.append({'name':name,'targets':list(map(str,targets)),'scope':'Guidance membership with stored untrusted GB only;no necessity adopted until primitive replay.'})
Path('work/960_square_front_targets.json').write_text(json.dumps(reports,indent=2)+'\n')
