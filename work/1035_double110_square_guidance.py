import sys,json,os,subprocess,re;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'double3_lambda110');v=D['symbols'];h=s.Symbol('h');S=D['matrix'][:6,:6];Q=s.zeros(6)
for i in range(6):
 for j in range(i+1,6):
  a,b,c,d=[k for k in range(6)if k not in(i,j)];Q[i,j]=(-1)**(i+j)*(S[a,b]*S[c,d]-S[a,c]*S[b,d]+S[a,d]*S[b,c]);Q[j,i]=-Q[i,j]
assert(S*Q-D['pfaffian'].as_expr()*s.eye(6)).applyfunc(s.expand)==s.zeros(6);ir=next(j for j in range(1009)if j*j%1009==1008);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';folder=Path('work/1035_double110_square_guidance');folder.mkdir(exist_ok=True);reports=[]
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
for case,su in [('off0',{1:1,0:1}),('off3',{1:1,0:0,3:1})]:
 G=(Path('work/1019_double110_modular')/('double3_lambda110_'+case+'_basis.txt')).read_text().strip()
 for sign in(1,-1):
  u=s.Matrix([1,0,0,0,2*sign*s.I,0]);ell=s.Matrix([0,1,0,sign*s.I]);assert(D['frame'][:,:6]*u-s.Matrix(list(ell*ell.T))).applyfunc(s.expand)==s.zeros(16,1);targets=(D['matrix'][6:,:6]*Q*u).applyfunc(s.expand)
  for j,co in su.items():targets=targets.subs(v[j],co).applyfunc(s.expand)
  targets=targets.xreplace({s.I:s.Integer(ir)}).applyfunc(s.expand);name=case+'_'+str(sign);path=folder/(name+'.sing');path.write_text('ring r=1009,('+','.join(map(str,v))+',h),dp;ideal G=std(ideal('+G+'));ideal T='+','.join(fmt(pp)for pp in targets)+';ideal R=reduce(T,G);print("COUNT");size(R);write("'+str((folder/(name+'_remainders.txt')).resolve())+'",string(R));print("DONE");quit;\n');rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=30);assert rr.returncode==0 and'DONE'in rr.stdout and not rr.stderr.strip()and not any(x.lstrip().startswith('?')for x in rr.stdout.splitlines());count=int(re.search(r'COUNT\s+(\d+)',rr.stdout).group(1));print(name,'NONZERO',count,flush=True);reports.append({'case':case,'square':'(b'+('+'if sign==1 else'-')+'id)^2','nonzero':count})
(folder/'report.json').write_text(json.dumps(reports,indent=2)+'\n')
