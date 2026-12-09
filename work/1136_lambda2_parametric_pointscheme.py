import sys,os,subprocess,resource,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor,as_completed
from scalar_quarter_finite_three_model import build_model
D=build_model(True,'simple3_lambda2');n=s.Symbol('nn');ii=s.Symbol('ii');x=s.symbols('x:4');C0=D['matrix'];folder=Path('work/1136_lambda2_parametric_pointscheme');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp.xreplace({s.I:ii}),x[1],x[2],x[0],domain=s.QQ.frac_field(ii,n)).terms():
  word='*'.join(str(v)+('^'+str(e)if e>1 else'')for v,e in zip((x[1],x[2],x[0]),mon)if e);terms.append('('+str(co).replace('**','^')+')'+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def run(N):
 name='generic'if N is None else'sample'+str(N);N=n if N is None else s.Integer(N);vals={int(j):s.sympify(co,locals={'n':N})for j,co in json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda2_main_candidates.json').read_text())[0].items()};C=C0.subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=s.Matrix(6,4,lambda j,k:sum(x[a]*R[4*a+k,j]for a in range(4))).subs(x[3],1);polys=[s.expand(M[list(rows),:].det())for rows in combinations(range(6),4)];target=folder/(name+'_basis.txt');target.unlink(missing_ok=True);script='ring r=(0,'+('nn,'if N==n else'')+'ii),(x1,x2,x0),lp;minpoly=ii^2+1;option(redSB);option(redTail);ideal J='+','.join(fmt(q)for q in polys if q!=0)+';ideal G=std(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("DCHART_POINTSCHEME_DONE");quit;';path=folder/(name+'.sing');path.write_text(script)
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=55,preexec_fn=limit);print(name,rr.stdout,rr.stderr,flush=True);assert rr.returncode==0 and'DCHART_POINTSCHEME_DONE'in rr.stdout and not rr.stderr.strip()and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines())
with ThreadPoolExecutor(max_workers=2)as pool:
 for f in as_completed([pool.submit(run,N)for N in(0,1,-1,None)]):f.result()
