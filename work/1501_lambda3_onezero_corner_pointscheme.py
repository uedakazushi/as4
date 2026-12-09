import sys,json,sympy as s,os,subprocess,time
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring
u=s.Symbol('u');K=s.QQ_I;rec=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());R=s.Matrix([[s.cancel(s.sympify(q,locals={'u':u}).subs(u,1))for q in row]for row in rec['relations']]);x=s.symbols('x:4');PR=K.poly_ring(*x);M=s.Matrix(6,4,lambda j,k:sum(x[a]*R[j,4*a+k]for a in range(4)));polys=[PR.to_sympy(DM.from_Matrix(M[list(rows),:]).convert_to(PR).det())for rows in combinations(range(6),4)];base='work/1501_lambda3_onezero_corner_points';env=dict(os.environ,LD_LIBRARY_PATH='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu',SINGULAR_PROCS_DIR='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD')
for k in range(3):
 vs=list(x[k+1:]);su={**{x[j]:0 for j in range(k)},x[k]:1};RR,*_=ring(vs,K);pp=[RR.from_expr(s.expand(p.subs(su)))for p in polys]
 def emit(p):
  out=[]
  for mon,co in p.terms():
   a,b=s.expand(K.to_sympy(co)).as_real_imag();term='(number('+str(a)+')+ii*number('+str(b)+'))'
   for var,e in zip(vs,mon):
    if e:term+='*'+str(var)+('^'+str(e)if e!=1 else'')
   out.append(term)
  return '+'.join(out)or'0'
 script='ring T=(0,ii),('+','.join(map(str,vs))+'),lp;minpoly=ii^2+1;short=0;ideal J='+','.join(emit(p)for p in pp)+';ideal G=std(J);print("CORNER_POINTSCHEME_PATCH_'+str(k)+'");dim(G);vdim(G);G;quit;';Path(base+str(k)+'.sing').write_text(script);start=time.monotonic();rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',base+str(k)+'.sing'],env=env,capture_output=True,text=True,timeout=90);Path(base+str(k)+'.out').write_text(rr.stdout);Path(base+str(k)+'.err').write_text(rr.stderr);assert rr.returncode==0 and not rr.stderr and not any(q.lstrip().startswith('?')for q in rr.stdout.splitlines());print('PATCH',k,'SECONDS',time.monotonic()-start,rr.stdout,flush=True)
