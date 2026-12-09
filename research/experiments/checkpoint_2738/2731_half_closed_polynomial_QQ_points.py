"""Closed point scheme over QQ with an explicit ii²+1 ideal; exact control and FGLM."""
import json,time,itertools,subprocess,os
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
start=time.monotonic();data=json.loads(Path('work/2730_half_original_data.json').read_text());R=[[s.sympify(c,locals={'I':s.I})for c in row]for row in data['R']];PR,*p=ring(s.symbols('p:4'),s.QQ_I);M=[[sum((PR.domain.from_sympy(R[4*i+j][k])*p[j]for j in range(4)),PR.zero)for k in range(6)]for i in range(4)]
def det(cols):
 out=PR.zero
 for perm in itertools.permutations(range(4)):
  term=PR.domain.convert((-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4)))
  for i,j in enumerate(perm):term*=M[i][cols[j]]
  out+=term
 return out
p1,p2,p3=s.symbols('p1 p2 p3');expressions=[det(cols).as_expr().subs(s.Symbol('p0'),1)for cols in itertools.combinations(range(6),4)]
def text(poly):
 terms=[]
 for mon,co in s.Poly(poly,p1,p2,p3,domain=s.QQ_I).terms():
  a,b=s.expand(co).as_real_imag();factors=['('+str(a)+'+('+str(b)+')*ii)']+[str(v)+'^'+str(int(e))for v,e in zip([p1,p2,p3],mon)if e];terms.append('*'.join(factors))
 return '+'.join(terms)or'0'
source='ring r0=0,(p1,p2,p3,ii),dp;short=0;option(redSB);ideal J='+','.join(text(e)for e in expressions)+',ii^2+1;ideal G=std(J);print("HALF_ORIGINAL_QQ_POINT_DONE");print(dim(G));print(vdim(G));ideal C=reduce(J,G);int j;for(j=1;j<=ncols(C);j++){if(C[j]!=0){ERROR("OriginalInputNotIncluded");}}print("ORIGINAL_AND_II_CONTROL_INCLUDED");ring rl=0,(p1,p2,p3,ii),lp;short=0;ideal L=fglm(r0,G);print("HALF_ORIGINAL_QQ_LEX");print(L);quit;\n';p=Path('work/2731_half_closed_polynomial_QQ_points.sing');p.write_text(source);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],capture_output=True,text=True,env=env,timeout=45);Path('work/2731_half_closed_polynomial_QQ_points_raw.txt').write_text(out.stdout+out.stderr);assert out.returncode==0 and not any(line.lstrip().startswith('?')for line in out.stdout.splitlines());assert 'ORIGINAL_AND_II_CONTROL_INCLUDED'in out.stdout and'HALF_ORIGINAL_QQ_LEX'in out.stdout;print('HALF_ORIGINAL_QQ_POINT_GB_PASS',time.monotonic()-start,flush=True);print(out.stdout[:1300],flush=True)
