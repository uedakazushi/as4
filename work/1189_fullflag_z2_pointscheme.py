import sys,os,subprocess,resource,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor,as_completed
from scalar_quarter_finite_three_model import build_model
from sympy.polys.matrices import DomainMatrix as DM
D=build_model(False,'simple3_flag_full');z=s.Symbol('z');values=json.loads(Path('work/1166_fullflag_branch1_growth_report.json').read_text())['coords'];C=D['matrix'].subs({D['symbols'][int(j)]:s.sympify(co,locals={'z':z}).subs(z,2)for j,co in values.items()}).applyfunc(s.expand)
R=(D['frame']*C[:,:6]).applyfunc(s.expand);x=s.symbols('x:4');ii=s.Symbol('ii');M=s.Matrix(6,4,lambda j,k:sum(x[a]*R[4*a+k,j]for a in range(4)));polyring=s.QQ_I.poly_ring(*x);polys=[polyring.to_sympy(DM.from_Matrix(M[list(rows),:]).convert_to(polyring).det())for rows in combinations(range(6),4)];folder=Path('work/1189_fullflag_z2_pointscheme');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp.xreplace({s.I:ii}),*x,domain=s.QQ.frac_field(ii)).terms():
  word='*'.join(str(v)+('^'+str(e)if e>1 else'')for v,e in zip(x,mon)if e);cc=str(co).replace('**','^');terms.append('('+cc+')'+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
def run(j):
 su={**{x[k]:0 for k in range(j)},x[j]:1};pp=list({s.expand(q.subs(su))for q in polys}-{s.Integer(0)});variables=[str(z)for z in x[j+1:]];variables=variables or['dummy'];target=folder/('patch'+str(j)+'_basis.txt');target.unlink(missing_ok=True);script='ring r=(0,ii),('+','.join(variables)+'),lp;minpoly=ii^2+1;option(redSB);option(redTail);ideal J='+','.join(fmt(q)for q in pp)+';ideal G=std(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("POINTSCHEME_DONE");quit;';path=folder/('patch'+str(j)+'.sing');path.write_text(script)
 def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=25,preexec_fn=limit);print('PATCH',j,rr.stdout,rr.stderr,flush=True);assert rr.returncode==0 and'POINTSCHEME_DONE'in rr.stdout and not rr.stderr.strip()and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines())
with ThreadPoolExecutor(max_workers=3)as pool:
 for f in as_completed([pool.submit(run,j)for j in range(1)]):f.result()
