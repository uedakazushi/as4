import json,sympy as s,os,subprocess,time,sys
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
xx=s.symbols('x:12');r,t=s.symbols('r s');yy=s.symbols('y:8');h=s.Symbol('h');loc={str(q):q for q in xx};vals=[1,r,t,yy[0],yy[1],yy[2],yy[3],-yy[2],yy[4],yy[5],yy[6],yy[7]];su=dict(zip(xx,vals));K=s.QQ.frac_field(r,t);rec=json.loads(Path('work/1245_lambda3_projected_kernel_CRT_certificate.json').read_text());L=[s.expand(s.sympify(p,locals=loc).subs(su,simultaneous=True))for p in rec['linear_polynomials']];M=s.Matrix([[s.diff(p,y)for y in yy]for p in L]);E,piv=DM.from_Matrix(M).convert_to(K).rref();assert len(piv)==2;EE=E.to_Matrix();solution={yy[p]:s.factor(-sum(EE[j,k]*yy[k]for k in range(8)if k not in piv))for j,p in enumerate(piv)};print('LINEAR_PIVOTS',piv,'SOLUTION',solution,flush=True);denoms=[s.factor(s.denom(q))for q in solution.values()];data=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());orig=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());variables=[y for j,y in enumerate(yy)if j not in piv]+[h];Q=[]
for p in data['Schur_constraints']+data['reduced_Q5']:
 Q.append(s.Poly(s.sympify(p,locals=loc).subs(su,simultaneous=True).subs(solution,simultaneous=True),*variables,domain=K))
P=s.Poly(s.sympify(orig['Pfaffian_numerator'],locals=loc).subs(su,simultaneous=True).subs(solution,simultaneous=True),*variables,domain=K);Q.append(s.Poly(h*P.as_expr()-1,*variables,domain=K))
folder=Path('work/1282_lambda3_generic_two_linear_reduction');folder.mkdir(exist_ok=True);Path('work/1282_lambda3_generic_two_linear_reduction_report.json').write_text(json.dumps({'scope':'GenericQQ(r,s)only,pivotdenominatorboundariesnotcovered.','pivots':piv,'solutions':{str(k):str(v)for k,v in solution.items()},'denominators':list(map(str,denoms))},indent=2)+'\n')
def fmt(p):
 out=[]
 for mon,c in p.terms():
  word='*'.join(str(x)+('^'+str(e)if e>1 else'')for x,e in zip(variables,mon)if e);cc=str(c).replace('**','^');out.append('('+cc+')'+('*'+word if word else''))
 return '+'.join(out).replace('+-','-')or'0'
target=folder/'basis.txt';target.unlink(missing_ok=True);script='ring rr=(0,r,s),('+','.join(map(str,variables))+'),dp;option(redSB);option(redTail);ideal J='+','.join(fmt(p)for p in Q)+';ideal G=std(J);print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("GENERIC_TWO_LINEAR_DONE");quit;';path=folder/'input.sing';path.write_text(script);print('INPUT_READY',len(script),'TERMS',list(map(lambda p:len(p.terms()),Q)),flush=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';start=time.monotonic()
try:
 result=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=80);print('RETURN',result.returncode,'SECONDS',time.monotonic()-start,result.stdout,result.stderr,flush=True);assert result.returncode==0 and 'GENERIC_TWO_LINEAR_DONE'in result.stdout and not result.stderr.strip() and not any(q.lstrip().startswith('?')for q in result.stdout.splitlines())
except subprocess.TimeoutExpired as exc:print('TIMEOUT',str(exc.stdout)[-1000:],flush=True)
