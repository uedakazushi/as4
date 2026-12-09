import json,time,sys
from pathlib import Path
from itertools import product
import sympy as s
from flint import nmod_mat
q,ss=s.symbols('q s');start=time.monotonic();rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());R=[[s.cancel(s.sympify(c,locals={'q':q,'s':ss}).subs({q:s.Rational(1,2),ss:s.Rational(5,3)},simultaneous=True))for c in row]for row in rec['R']];records=[]
for prime in(73,):
 ii=int(s.sqrt_mod(prime-1,prime))
 def gf(c):
  a,b=s.expand(c).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
 rows=[[gf(c)for c in row]for row in R];points=[]
 for leading in range(4):
  for tail in product(range(prime),repeat=3-leading):
   pt=[0]*leading+[1]+list(tail);M=nmod_mat([[sum(pt[a]*rows[4*a+k][j]for a in range(4))%prime for k in range(4)]for j in range(6)],prime)
   if M.rank()<4:points.append(pt)
 print('GENERIC_MODULAR_POINTS',prime,len(points),points,'SECONDS',time.monotonic()-start,flush=True);records.append({'prime':prime,'i':ii,'q':2,'s':3,'points':points})
Path('work/1603_lambda3_Tzero_modular_points_report.json').write_text(json.dumps({'scope':'Discoveryonly;noQQclassificationorregularityconclusion.','cases':records},indent=2)+'\n')
