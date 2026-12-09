import sys,json,os,subprocess
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
x=s.symbols('x:4');ii=s.Symbol('ii');loc={str(q):q for q in x};loc['ii']=s.I
pp=s.sympify('['+Path('work/1175_fullflag_branch1_sample_pointscheme/patch0_basis.txt').read_text().replace('^','**')+']',locals=loc);print('POINT_FACTOR',s.factor(pp[0],extension=s.I),flush=True);roots=s.roots(pp[0],x[3]);points=[]
for root in roots:
 if root==0:continue
 eq=[s.factor(p.subs(x[3],root),extension=s.I)for p in pp[1:]]
 for sol in s.solve(eq,[x[1],x[2]],dict=True):
  if all(s.simplify(p.subs(sol))==0 for p in eq):
   point=[s.Integer(1),sol[x[1]],sol[x[2]],root];print('POINT',list(map(str,point)),flush=True)
   try:
    [s.QQ_I.from_sympy(s.simplify(q)) for q in point];points.append([str(s.simplify(q))for q in point])
   except Exception:pass
Path('work/1178_fullflag_rational_points.json').write_text(json.dumps(points,indent=2)+'\n')
folder=Path('work/1177_fullflag_boundary_QQ');script=(folder/'boundary.sing').read_text();a=script.index('print("DIM")');script='LIB "primdec.lib";\n'+script[:a]+'list L=minAssGTZ(G);print("NCOMP");size(L);for(int j=1;j<=size(L);j++){print("COMP");j;print(L[j]);}print("BOUNDARY_COMPONENTS_DONE");quit;';p=Path('work/1178_fullflag_boundary_components.sing');p.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(p)],env=env,capture_output=True,text=True,timeout=30);print(r.stdout,r.stderr,flush=True)
