import sympy as s,json
from pathlib import Path
from functools import lru_cache
A=s.symbols('A',nonzero=True);K=-s.I*A-1/A
# Coordinates a=0,b=1,c=2,d=3; normal order b<c<a<d.
rules={(0,1):{(2,0):A,(1,3):K},(0,2):{(1,0):A,(2,3):-K},(3,1):{(1,0):s.I*A,(2,3):-A},(3,2):{(2,0):-s.I*A,(1,3):-A},(3,0):{(0,3):-1},(2,1):{(1,2):-1}}
def add(*parts):
 out={}
 for P in parts:
  for w,v in P.items():out[w]=out.get(w,0)+v
 return {w:s.cancel(v)for w,v in out.items()if s.cancel(v)!=0}
def scale(P,c):return {w:s.cancel(c*v)for w,v in P.items()}
@lru_cache(None)
def nf(word):
 for j in range(len(word)-1):
  pair=word[j:j+2]
  if pair in rules:return add(*[scale(nf(word[:j]+ww+word[j+2:]),co)for ww,co in rules[pair].items()])
 return {word:s.Integer(1)}
critical=[(x,y,z)for x in range(4)for y in range(4)for z in range(4)if(x,y)in rules and(y,z)in rules]
for word in critical:
 left=add(*[scale(nf(ww+word[2:]),co)for ww,co in rules[word[:2]].items()]);right=add(*[scale(nf(word[:1]+ww),co)for ww,co in rules[word[1:]].items()]);res=add(left,scale(right,-1));print('DIAMOND',word,'ZERO',not res,'RES',res,flush=True)
Path('work/451_four_matching_pbw.json').write_text(json.dumps({'critical_words':critical,'rules':{str(k):{str(w):str(v)for w,v in rr.items()}for k,rr in rules.items()}},indent=2)+'\n')
