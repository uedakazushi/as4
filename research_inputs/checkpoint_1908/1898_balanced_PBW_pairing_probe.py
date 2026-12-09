import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,LEFT
loc=dict(zip(['a','b','c','d'],Y));rec=json.load(open('work/1896_balanced_rank2_nondeg_sample.json'));D=reconstruct([s.sympify(q,locals=loc) for q in rec['quadrics']]);t=s.Symbol('t',real=True);values={1:1,4:t/2,8:t,10:-(1+t*t)/2};w=D['tensor_columns']*D['kernel']*s.Matrix([values.get(j,0) for j in range(12)]);flat=s.Matrix([[w[64*j+16*x+4*y+z] for x,y,z in product(range(4),repeat=3)] for j in range(4)]);cols=flat.subs(t,1).rref()[1];minor=s.factor(flat[:,list(cols)].det());print('FLAT_COLS',cols,'MINOR',minor,flush=True)
r=s.Symbol('r',nonzero=True);rules={(3,0):{(0,3):r},(1,0):{(0,1):1/r},(1,3):{(3,1):s.I,(0,0):1-s.I},(2,0):{(0,2):s.I,(3,3):1-s.I},(2,3):{(3,2):r},(2,1):{(1,2):-1/r,(0,3):2}};order={0:0,3:1,1:2,2:3};key=lambda w:tuple(order[j] for j in w)
assert all(key(w)<key(lead) for lead,rhs in rules.items() for w in rhs)
def nf(poly):
 pending={w:s.cancel(c) for w,c in poly.items() if c};out={}
 while pending:
  word=max(pending,key=key);co=pending.pop(word);hit=next((j for j in range(len(word)-1) if word[j:j+2] in rules),None)
  if hit is None:out[word]=s.cancel(out.get(word,0)+co);continue
  for repl,cc in rules[word[hit:hit+2]].items():
   ww=word[:hit]+repl+word[hit+2:];nn=s.cancel(pending.get(ww,0)+co*cc)
   if nn:pending[ww]=nn
   else:pending.pop(ww,None)
 return {w:c for w,c in out.items() if c}
critical=[]
for i,j,k in product(range(4),repeat=3):
 if (i,j) not in rules or (j,k) not in rules:continue
 p={}
 for word,c in rules[i,j].items():p[word+(k,)]=p.get(word+(k,),0)+c
 for word,c in rules[j,k].items():p[(i,)+word]=p.get((i,)+word,0)-c
 assert not nf(p);critical.append((i,j,k))
print('BALANCED_FULL_PBW_PASS','critical',critical,flush=True)
