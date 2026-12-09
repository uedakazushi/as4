import sys,json,os,subprocess
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
rec=json.loads(Path('work/1231_lambda3_QQ_low23_quadratic_growth_report.json').read_text());R=s.Matrix([[s.expand(s.sympify(co))for co in row]for row in rec['QQI_transformed_relations']]);R=s.Matrix(16,6,lambda j,k:R[j,k]/s.Integer(3456)**(int(j//4==3)+int(j%4==3)));E,piv=DM.from_Matrix(R.T.applyfunc(s.expand)).convert_to(s.QQ_I).rref();R=E.to_Matrix().T;R=R.applyfunc(s.expand);x=s.symbols('x:4');ii=s.Symbol('ii');M=s.Matrix(6,4,lambda j,k:sum(x[a]*R[4*a+k,j]for a in range(4)));PR=s.QQ_I.poly_ring(*x);polys=[PR.to_sympy(DM.from_Matrix(M[list(rows),:]).convert_to(PR).det())for rows in combinations(range(6),4)];su={x[0]:1};pp=[s.expand(p.subs(su))for p in polys if p!=0];allvars=[x[1],x[2],x[3]]
def fmt(p):
 out=[]
 for mon,c in s.Poly(p,*allvars,domain=s.QQ_I).terms():
  word='*'.join(str(v)+('^'+str(e)if e>1 else'')for v,e in zip(allvars,mon)if e);cc=str(s.expand(c).xreplace({s.I:ii})).replace('**','^');out.append('('+cc+')'+('*'+word if word else''))
 return '+'.join(out).replace('+-','-')or'0'
folder=Path('work/1268_lambda3_special_pointscheme');folder.mkdir(exist_ok=True);target=folder/'patch0_basis.txt';target.unlink(missing_ok=True);script='ring r=(0,ii),(x1,x2,x3),lp;minpoly=ii^2+1;option(redSB);option(redTail);ideal J='+','.join(fmt(p)for p in pp)+';ideal G=std(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("SPECIAL_POINTSCHEME_DONE");quit;';path=folder/'patch0.sing';path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=30);print(rr.stdout,rr.stderr,flush=True);assert rr.returncode==0 and'SPECIAL_POINTSCHEME_DONE'in rr.stdout and not rr.stderr.strip()and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines());Path('work/1268_lambda3_special_relations.json').write_text(json.dumps([[str(c)for c in row]for row in R.tolist()],indent=2)+'\n')
