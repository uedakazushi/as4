import sys,time,json
from pathlib import Path
from itertools import product
from math import lcm
import sympy as s
from flint import fmpz_mat
sys.path.insert(0,'code');sys.path.insert(0,'work')
from importlib import import_module
D=import_module('830_planar_model').model('planar_simple4');t=s.sympify(sys.argv[1]);n=int(sys.argv[2]);C=D['matrix'].subs({v:{0:1,4:1,5:t,17:1}.get(j,0)for j,v in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);size=4**n;integer_rows=[];start=time.monotonic()
for pos in range(n-1):
 for left in product(range(4),repeat=pos):
  for right in product(range(4),repeat=n-2-pos):
   for rel in R.T.tolist():
    entries=[];den=1
    for(a,b),co in zip(product(range(4),repeat=2),rel):
     if co:
      re,im=map(s.Rational,co.as_real_imag());den=lcm(den,int(re.q),int(im.q));index=0
      for x in left+(a,b)+right:index=4*index+x
      entries.append((index,re,im))
    row=[0]*(2*size);other=[0]*(2*size)
    for j,re,im in entries:aa,bb=int(re*den),int(im*den);row[j]=aa;row[size+j]=-bb;other[j]=bb;other[size+j]=aa
    integer_rows.extend((row,other))
rank=fmpz_mat(integer_rows).rank();print('EXACT_HILBERT','t',t,'degree',n,'dimension',size-rank//2,'rank',rank,'seconds',round(time.monotonic()-start,2),flush=True)
