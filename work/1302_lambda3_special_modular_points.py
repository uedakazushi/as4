import sys,json,os,subprocess,sympy as s
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from sympy.polys.matrices import DomainMatrix as DM
from flint import nmod_poly
prime=2069;ii=164;K=s.GF(prime);record=json.loads(Path('work/1268_lambda3_special_relations.json').read_text());R=s.Matrix([[s.sympify(c)for c in row]for row in record])
def gf(c):
 a,b=s.expand(c).as_real_imag();return (int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
R=R.applyfunc(gf);x=s.symbols('x:4');PR=K.poly_ring(*x);M=s.Matrix(6,4,lambda j,k:sum(x[a]*R[4*a+k,j]for a in range(4)));polys=[PR.to_sympy(DM.from_Matrix(M[list(rows),:]).convert_to(PR).det())for rows in combinations(range(6),4)];folder=Path('work/1302_lambda3_modular_points');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def patch(k):
 vs=list(x[k+1:]);su={**{x[j]:0 for j in range(k)},x[k]:1};pp=[s.Poly(p.subs(su),*vs,modulus=prime)for p in polys];target=folder/('patch'+str(k)+'.txt');target.unlink(missing_ok=True)
 if not vs:return []
 script='ring rr='+str(prime)+',('+','.join(map(str,vs))+'),lp;option(redSB);option(redTail);ideal J='+','.join(str(p.as_expr()).replace('**','^')for p in pp)+';ideal G=std(J);write("'+str(target.resolve())+'",string(G));print("MODPOINT_PASS");quit;';path=folder/('patch'+str(k)+'.sing');path.write_text(script);run=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=35);assert run.returncode==0 and'MODPOINT_PASS'in run.stdout and not run.stderr.strip()and not any(q.lstrip().startswith('?')for q in run.stdout.splitlines());G=[s.Poly(p,*vs,modulus=prime)for p in s.sympify('['+target.read_text().replace('^','**')+']',locals=dict(zip(map(str,vs),vs)))];out=[]
 def recurse(j,tail):
  if j<0:
   point=[0]*k+[1]+[tail[q]for q in vs];out.append(point);return
  current=vs[j];univ=None
  for p in G:
   expr=s.expand(p.as_expr().subs(tail))
   if expr.free_symbols-{current}:continue
   un=s.Poly(expr,current,modulus=prime);cp=nmod_poly([int(c)%prime for c in reversed(un.all_coeffs())],prime)
   if not cp:continue
   univ=cp if univ is None else univ.gcd(cp)
  assert univ is not None,('Nonfinitefiber',k,j,tail)
  if univ.degree()==0:return
  co,fs=univ.factor();assert all(p.degree()==1 for p,e in fs),('Notfullysplit',k,j,[(p.degree(),e)for p,e in fs])
  for p,e in fs:
   root=(-int(p[0])*pow(int(p[1]),-1,prime))%prime;recurse(j-1,{**tail,current:root})
 recurse(len(vs)-1,{})
 for point in out:assert all(int(p.subs(dict(zip(x,point))))%prime==0 for p in polys)
 print('MODPOINT_PATCH',k,'POINTS',len(out),flush=True);return out
with ThreadPoolExecutor(max_workers=3)as pool:points=sum(list(pool.map(patch,range(3))),[])
# The final coordinate point is checked directly.
last=[0,0,0,1]
if all(int(p.subs(dict(zip(x,last))))%prime==0 for p in polys):points.append(last)
Path('work/1302_lambda3_special_modular_points_report.json').write_text(json.dumps({'prime':prime,'i':ii,'points':points,'scope':'GFdiscoveryonly;noQQorKoszulproof.'},indent=2)+'\n');print('TOTAL_MODPOINTS',len(points),points,flush=True)
