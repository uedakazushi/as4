import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
from itertools import combinations
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);pairs=list(combinations(range(4),2))
for a in[s.Rational(1),s.Rational(2)]:
 sub={v:0 for v in z};sub.update({z[6]:1,z[3]:1,z[7]:1,z[17]:1,z[14]:a,z[15]:2*a*a,z[12]:2*a*a,z[2]:-4*a**3,z[1]:4*a**3,z[9]:-1/(2*a*a),z[0]:1/(2*a*a)+4*a*a,z[11]:2*a,z[5]:2*a});CC=C.subs(sub);print('s',a,'rankC',CC.rank(),flush=True);Th=(s.I*CC[6:,:6]*CC[:6,:6].inv()).applyfunc(s.cancel);R=s.zeros(16,6)
 for j,(u,v)in enumerate(pairs):
  R[4*u+v,j]+=s.Rational(1,2);R[4*v+u,j]+=s.Rational(1,2)
  for k,(u,v)in enumerate(pairs):R[4*u+v,j]+=Th[k,j];R[4*v+u,j]-=Th[k,j]
 M=s.Matrix.hstack(*[s.kronecker_product(R,s.eye(4)[:,j])for j in range(4)],*[s.kronecker_product(s.eye(4)[:,j],R)for j in range(4)]);print('H3',64-DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rank(),flush=True)

 from itertools import product
 words=list(product(range(4),repeat=4));idx={w:j for j,w in enumerate(words)};M4=s.zeros(256,288);col=0
 for pos in range(3):
  for left in product(range(4),repeat=pos):
   for right in product(range(4),repeat=2-pos):
    for j in range(6):
     for u,v in product(range(4),repeat=2):M4[idx[left+(u,v)+right],col]=R[4*u+v,j]
     col+=1
 print('H4',256-DomainMatrix.from_Matrix(M4).convert_to(s.QQ_I).rank(),flush=True)
