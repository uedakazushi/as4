import json,sys,sympy as s
from pathlib import Path
from itertools import permutations,product
from sympy.polys.matrices import DomainMatrix
raw=json.loads(Path('work/707_v10zero_relations.json').read_text());a0,t,beta,eps=s.symbols('a0 t beta eps');R=s.Matrix([[s.sympify(co,locals={str(x):x for x in (a0,t,beta,eps)}).subs({a0:1,t:0,beta:0})for co in rr]for rr in raw['relations']]);K=s.QQ_I

from flint import fmpz_mat
from math import lcm
import time
start=__import__('time').monotonic();rows=[]
for pos in range(4):
 for left in product(range(4),repeat=pos):
  for right in product(range(4),repeat=3-pos):
   for rr in R.tolist():
    entries=[];den=1
    for(a,b),co in zip(product(range(4),repeat=2),rr):
     if co:
      re,im=co.as_real_imag();re,im=s.Rational(re),s.Rational(im);den=lcm(den,int(re.q),int(im.q));ind=0
      for x in left+(a,b)+right:ind=4*ind+x
      entries.append((ind,re,im))
    row=[0]*2048;other=[0]*2048
    for k,re,im in entries:
     a,b=int(re*den),int(im*den);row[k]=a;row[1024+k]=-b;other[k]=b;other[1024+k]=a
    rows.extend((row,other))
print('SHAPE',len(rows),2048,'SECONDS',time.monotonic()-start,flush=True);rank=fmpz_mat(rows).rank();assert rank%2==0;print('EXACT_QQI_DEGREE5_DIM',1024-rank//2,'RANK_QQ',rank,'SECONDS',time.monotonic()-start,flush=True)
