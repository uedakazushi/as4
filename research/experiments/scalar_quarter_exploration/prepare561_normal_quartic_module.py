import sympy as s,json
from pathlib import Path
from itertools import product
u=s.Symbol('u');D=json.loads(Path('work/508_ten_relations.json').read_text());R=s.Matrix([[s.sympify(v,locals={'u':u})for v in row]for row in D['relations']]);den=2*u**2*(1+4*u**4);R=(den*R).applyfunc(s.cancel)
for v in R:s.Poly(v,u)
def fmt(e):return str(s.expand(e)).replace('I','j').replace('**','^')
def index(w):
 n=0
 for a in w:n=4*n+a
 return n+1
scripts=['ring r=(0,j),(u),(c,dp);','minpoly=j^2+1;'];terms=[]
for slot in range(4):
 for pre in product(range(4),repeat=slot):
  for post in product(range(4),repeat=3-slot):
   for r in range(6):
    vs=[]
    for a,b in product(range(4),repeat=2):
     co=R[r,4*a+b]
     if co!=0:vs.append('('+fmt(co)+')*gen('+str(index(pre+(a,b)+post))+')')
    terms.append('+'.join(vs))
scripts.append('module M='+',\n'.join(terms)+';');q={(1,0,0,1):1,(0,1,1,0):-1};targets=[]
for a in range(4):
 vs={}
 for w,c in q.items():
  k=index(w+(a,));vs[k]=vs.get(k,0)+c;k=index((a,)+w);vs[k]=vs.get(k,0)-s.I*c
 targets.append('+'.join('('+fmt(c)+')*gen('+str(k)+')'for k,c in vs.items()if c))
scripts+=['module T='+','.join(targets)+';','print("START NORMAL QUARTIC MODULE");','module G=std(M);','print("GB_SIZE");size(G);','for(int n=0;n<=5;n++){print("POWER "+string(n));print(reduce((('+fmt(den)+')^n)*T,G));}','quit;'];Path('work/561_normal_quartic_module.sing').write_text('\n'.join(scripts)+'\n')
