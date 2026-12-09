exec(open('work/688_curv211_pbw_probe.py').read().split('basewords=')[0])
import time
from flint import nmod_mat
prime=1009;root=next(j for j in range(prime)if(j*j+1)%prime==0)
def coeff(co):
 re,im=s.expand_complex(co).as_real_imag();re=s.Rational(re);im=s.Rational(im)
 return (int(re.p)*pow(int(re.q),-1,prime)+root*int(im.p)*pow(int(im.q),-1,prime))%prime
for deg in range(2,7):
 tm=time.monotonic();size=4**deg;rows=[]
 for pos in range(deg-1):
  for left in product(range(4),repeat=pos):
   for right in product(range(4),repeat=deg-pos-2):
    for rr in R.tolist():
     row=[0]*size
     for(a,b),co in zip(product(range(4),repeat=2),rr):
      if co:
       w=left+(a,b)+right;ind=0
       for x in w:ind=4*ind+x
       row[ind]=coeff(co)
     rows.append(row)
 rank=nmod_mat(rows,prime).rank();print('DEGREE',deg,'MODULAR_DIM',size-rank,'EXPECTED',s.binomial(deg+3,3),'SECONDS',time.monotonic()-tm,flush=True)
 if deg==4:
  QQrows=[]
  for pos in range(3):
   for left in product(range(4),repeat=pos):
    for right in product(range(4),repeat=2-pos):
     for rr in R.tolist():
      row=[K.zero]*256
      for(a,b),co in zip(product(range(4),repeat=2),rr):
       if co:
        ind=0
        for x in left+(a,b)+right:ind=4*ind+x
        row[ind]=K.from_sympy(co)
      QQrows.append(row)
  rankQQ=DomainMatrix(QQrows,(len(QQrows),256),K).rank();print('DEGREE4_EXACT_DIM',256-rankQQ,flush=True)
