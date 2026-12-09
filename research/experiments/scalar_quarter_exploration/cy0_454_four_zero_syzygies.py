import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};C=s.Matrix([[s.sympify(v,locals=ns)for v in row]for row in D['C']]);t,w,l=s.symbols('t w l');pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
for sign in[1,-1]:
 ii=sign*s.I;sub={zz:0 for zz in z};sub.update({z[0]:1,z[1]:1,z[2]:1,z[3]:l,z[10]:t,z[14]:w,z[11]:-2*ii*w,z[8]:-2*ii*t,z[5]:ii*(t-w),z[4]:-2*(t+w)});cc=C.subs(sub);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel);R=s.zeros(16,6)
 for j,(a,b)in enumerate(pairs):
  R[4*a+b,j]+=s.Rational(1,2);R[4*b+a,j]+=s.Rational(1,2)
  for k,(c,d)in enumerate(pairs):R[4*c+d,j]+=Th[k,j];R[4*d+c,j]-=Th[k,j]
 M=s.Matrix.hstack(*[s.kronecker_product(R,s.eye(4)[:,j])for j in range(4)],*[s.kronecker_product(s.eye(4)[:,j],R)for j in range(4)]);dom=s.QQ_I.frac_field(t,w,l);DM=DomainMatrix.from_Matrix(M).convert_to(dom);N=DM.nullspace().to_Matrix();free=list(DomainMatrix.from_Matrix(N).convert_to(dom).rref()[1]);N=(N[:,free].inv()*N).applyfunc(s.cancel);den=s.lcm([e.as_numer_denom()[1]for e in N]);print('SIGN',sign,'KERNEL',N.rows,'DEN',s.factor(den),flush=True);assert(M*N.T).applyfunc(s.cancel)==s.zeros(64,N.rows);Path(f'work/454_four_zero_syzygies_{sign}.json').write_text(json.dumps({'free':free,'N':[[str(e)for e in row]for row in N.tolist()],'denominator':str(s.factor(den))},indent=2)+'\n')
