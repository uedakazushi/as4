exec(open('work/cy0_263_outside_actions.py').read().split('records=[]')[0])
x,z=s.symbols('x z');extra=[('noniso_full_diag',[A*a,B*b,C*c,B**2/C*d],{ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,2)-ts[3]},A*B**3),('iso_B',[A*a,B*b+T*c,C*c,B**2/C*d-2*B*T/C*b-T*T/C*c],{ts[0]:x,ts[1]:0,ts[2]:z,ts[3]:0,ts[4]:-s.Rational(1,4),ts[5]:0,ts[6]:0},A*C*B**2)]
for name,images,sub,scale in extra:
 G=s.Matrix(images).jacobian(Y).T;P=s.kronecker_product(G,G)*Z;L=ZI*P[list(rows),:];out=(L*B0.subs(sub)*L.T/scale).applyfunc(s.factor);coords=(BI*s.Matrix(list(out))[list(idx),:]).applyfunc(s.factor);print(name,list(map(str,coords)),flush=True)
 assert (out-B0.subs(dict(zip(ts,coords)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
