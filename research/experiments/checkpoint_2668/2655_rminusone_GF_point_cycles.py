from pathlib import Path
import json
ns={};body=Path('work/2628_y_extra_GF_filtration_search.py').read_text().split('ideals={}')[0].replace('at=-2','at=-1');exec(body,ns);globals().update(ns)
text=Path('work/2654_rminusone_rankdrop_points_raw.txt').read_text().split('LEX_RANKDROP_R_MINUS_ONE\n')[1].split('[1]:')[0].strip()
p1,p2,p3=s.symbols('p1 p2 p3');exprs=[s.Poly(s.sympify(line.strip().rstrip(',').replace('^','**')),p1,p2,p3)for line in text.splitlines()if line.strip()]
def ev(poly,values):return sum(int(c)*pow(values[0],m[0],prime)*pow(values[1],m[1],prime)*pow(values[2],m[2],prime)for m,c in poly.terms())%prime
roots=[c for c in range(prime)if ev(exprs[0],[0,0,c])==0]
points=[]
for c in roots:
 A=(ev(exprs[1],[0,1,c])-ev(exprs[1],[0,0,c]))%prime;B=ev(exprs[1],[0,0,c])
 bs=[(-B*pow(A,-1,prime))%prime]if A else [b for b in range(prime)if ev(exprs[2],[0,b,c])==0]
 for b in bs:
  a=-ev(exprs[3],[0,b,c])%prime
  assert all(ev(poly,[a,b,c])==0 for poly in exprs)
  points.append([1,a,b,c])
def norm(row):
 iv=pow(next(c for c in row if c),-1,prime);return tuple(c*iv%prime for c in row)
allpoints={norm(p):p for p in points};cycles=[];seen=set()
for pp in list(allpoints):
 if pp in seen:continue
 cycle=[];p=pp
 while p not in cycle:
  cycle.append(p);T=leftkernel(matrix(multiply(1,p),6));assert len(T)==1;p=norm(T[0]);assert len(cycle)<20
 assert p==pp;seen.update(cycle);cycles.append(cycle)
print('ACTUAL_GF_RANKDROP_POINT_CYCLES',cycles,flush=True)
Path('work/2655_rminusone_GF_point_cycles.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY','prime':prime,'i_mod':im,'points':points,'cycles':cycles},indent=2)+'\n')
