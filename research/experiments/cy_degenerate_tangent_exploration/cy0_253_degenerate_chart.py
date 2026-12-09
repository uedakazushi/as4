import sympy as s,json
from pathlib import Path
a,b,c,d,A,al,be,mu,nu,xi,ka=s.symbols('a b c d A al be mu nu xi ka')
l=al*b+be*c;m=mu*b+nu*c;n=xi*b+mu*c
f1=b*l+d*m;f2=-c*l+d*n;f4=-c*m-b*n;f3=al*b*d-be*c*d+mu*d*d+ka*b*c
h=s.cancel((f1*f2+f3*f4)/(b*c));q=[a*a+h,a*b+f1,a*c+f2,a*d+f3,f4,b*c]
assert s.expand(q[0]*q[5]-q[1]*q[2]-q[3]*q[4])==0
qq=[s.expand(v.subs(a,A-mu*d-al*b+be*c)) for v in q]
u=[s.expand(qq[1]-2*be*qq[5]),s.expand(qq[2]+2*al*qq[5]),s.expand(qq[3]-ka*qq[5]),s.expand(qq[4]+2*mu*qq[5]),qq[5]]
assert u==[A*b+nu*c*d,A*c+xi*b*d,A*d,-xi*b*b-nu*c*c,b*c]
rem=s.expand(qq[0]+2*al*qq[1]-2*be*qq[2]+2*mu*qq[3]-ka*qq[4]-(A*A+nu*xi*d*d))
print('q0 normalized remainder=',s.factor(rem))
# Six quadrics in this branch are simultaneous sign-invariant after splitting two binary forms.
t=[A*A+nu*xi*d*d,*u]
mon=[s.prod(v**e for v,e in zip([A,b,c,d],ex)) for ex in [(i,j,k,4-i-j-k) for i in range(5) for j in range(5-i) for k in range(5-i-j)]]
products=[s.Poly(t[i]*t[j],A,b,c,d) for i in range(6) for j in range(i,6)]
M=s.Matrix([[p.coeff_monomial(mm) for p in products] for mm in mon]);kernel=M.nullspace();print('branch both nonzero: I2dim',len(kernel));z=s.symbols('z:6');zm=[z[i]*z[j] for i in range(6) for j in range(i,6)];print([s.factor(sum(v[i]*zm[i] for i in range(21))) for v in kernel])
Path('work/253_degenerate_chart.json').write_text(json.dumps({'branch_I_normalization_remainder':str(s.factor(rem)),'branch_I_relations':[str(s.factor(sum(v[i]*zm[i] for i in range(21)))) for v in kernel]},indent=2)+'\n')
tb,lb,lc,ld,nb=s.symbols('tb lb lc ld nb')
l=lb*b+lc*c+ld*d;n=nb*b+2*ld*c;t=tb*b-2*lc*d
q=[A*(A-2*l)-n*t,b*A,c*(A-2*l)+d*n,d*A+c*t,-b*n,b*c]
X=s.symbols('X');q=[s.expand(v.subs(A,X+2*lc*c)) for v in q]
print('singular pencil canonical quadrics',q)
print('q0 comb',s.factor(q[0]+2*lb*q[1]+2*ld*q[3]-2*lc*q[2]))
