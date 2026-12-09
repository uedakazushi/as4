from pathlib import Path
import json,itertools
import sympy as s
from flint import nmod_mat
prime=1009;data=json.loads(Path('work/2727_simultaneous_half_GF_data.json').read_text());R=data['R'];p1,p2,p3=s.symbols('p1 p2 p3');raw=Path('work/2727_simultaneous_half_GF_points_raw.txt').read_text().split('HALF_GF_LEX\n')[1].strip();expressions=[s.sympify(line.strip().rstrip(',').replace('^','**'))for line in raw.splitlines()if line.strip()];assignments=[{}]
for variable in [p3,p2,p1]:
 nexts=[]
 for assigned in assignments:
  equations=[]
  for expr in expressions:
   e=s.Poly(expr.subs(assigned),p1,p2,p3,modulus=prime).as_expr()
   if e!=0 and e.free_symbols<={variable}:equations.append(s.Poly(e,variable,modulus=prime))
  assert equations;G=equations[0]
  for e in equations[1:]:G=G.gcd(e)
  if G.degree()<1:continue
  roots=[(-int(G.nth(0))*pow(int(G.nth(1))%prime,-1,prime))%prime]if G.degree()==1 else[c for c in range(prime)if int(G.eval(c))%prime==0]
  nexts.extend([{**assigned,variable:c}for c in roots])
 assignments=nexts
points=[[1,int(a[p1]),int(a[p2]),int(a[p3])]for a in assignments]
for a in assignments:assert all(int(e.subs(a))%prime==0 for e in expressions)
def norm(row):
 iv=pow(next(c for c in row if c),-1,prime);return tuple(int(c)*iv%prime for c in row)
def successor(point):
 M=nmod_mat([[sum(point[j]*R[4*i+j][k]for j in range(4))%prime for k in range(6)]for i in range(4)],prime);NN,nul=M.transpose().nullspace();assert nul==1;return norm([int(NN[i,0])for i in range(4)])
cycles=[];seen=set()
for point in points:
 point=norm(point)
 if point in seen:continue
 path=[];p=point
 while p not in path and p not in seen:
  path.append(p);p=successor(p);assert len(path)<50
 if p in path:cycles.append(path[path.index(p):])
 seen.update(path)
print('HALF_GF_RATIONAL_POINT_CYCLES',cycles,flush=True);Path('work/2728_half_GF_point_cycles.json').write_text(json.dumps({'status':'GF_ONLY_NO_QQ_AS_PROOF','points':points,'cycles':cycles},indent=2)+'\n')
