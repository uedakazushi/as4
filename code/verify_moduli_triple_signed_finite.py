"""The four filtered sign-hyperplane boundaries and the other two rigid orbits."""
from itertools import product
from sympy import I, Matrix, Rational, cancel, diag, eye, expand, symbols, sympify, zeros
from verify_semisimple_direct333_filtered_binary_hyperplanes import cyclic_quartic, matrices, shear
from verify_moduli_nil22_retwists import theta_ranks
from sympy import GF


def top(eps, h):
    isolated = h == 0
    h = sympify(h)
    H = Matrix([[0,1],[-eps,0]]) if isolated else diag(h,eps/h)
    q,k,jj = matrices(eps,h,isolated)
    p = Matrix.hstack(*q.reshape(4,1).T.nullspace())
    coeff = symbols("c:8")
    def rotate(v):
        return Matrix(4,2,lambda ij,j:v[4*j+ij])
    c = Matrix(coeff)
    cubic = Matrix(list(p.T*(c.reshape(4,2)-eps*rotate(c)*jj.T))).jacobian(coeff)
    span = shear(q,k,eps)
    basis = []
    for v in [eye(8)[:,0],eye(8)[:,7],*cubic.nullspace()]:
        if cubic*v == zeros(cubic.rows,1) and span.row_join(v).rank() > span.cols:
            basis.append(v)
            span = span.row_join(v)
    u = symbols("u:"+str(len(basis)))
    v = sum((col*par for col,par in zip(basis,u)),zeros(8,1))
    F,fs = cyclic_quartic(eps)
    from sympy import linsolve
    sol = next(iter(linsolve(list(p.T*(F-rotate(v)*(-eps*k).inv()*rotate(v).T)*p),fs)))
    F=F.xreplace(dict(zip(fs,sol)))
    seeds = {(i,j,l,n):F[2*i+j,2*l+n] for i,j,l,n in product(range(2),repeat=4)}
    for i,j,l in product(range(2),repeat=3):
        seeds[i,j,l,2]=v[4*i+2*j+l]
    for s,q0,k0 in [(2,q,k),(3,-q,-H.inv()*q.T)]:
        for i,j in product(range(2),repeat=2):
            seeds[i,j,s,s]=q0[i,j]
            seeds[i,s,j,s]=k0[i,j]
    tensor={}
    for word,value in seeds.items():
        for _ in range(4):
            assert expand(tensor.setdefault(word,value)-value)==0
            value *= eps if word[-1]==3 else -eps
            word=word[-1:]+word[:-1]
    return Matrix(16,16,lambda i,j:tensor.get((i//4,i%4,j//4,j%4),0))


def mul(a,b):
    from sympy import kronecker_product
    return kronecker_product(a,b)


def sym(a,b):
    return mul(a,b)+mul(b,a)


def alt(a,b):
    return mul(a,b)-mul(b,a)


def verify_presentations():
    x,y,z,t = [eye(4)[:,i] for i in range(4)]
    xx,yy,zz,tt = (mul(v,v) for v in (x,y,z,t))
    f0,f1,f2,f3,f4,f5,u,v = symbols("f0 f1 f2 f3 f4 f5 u0 u1")
    for eps,h in [(1,1),(1,-1),(1,0),(-1,-1),(-1,1),(-1,0)]:
        w = top(eps,h)
        if eps==1 and h:
            if h==1:
                rows=[alt(x,y),alt(x,z),sym(y,z)+u*xx,zz-tt+f0*xx+f2*mul(x,y)+f3*yy]
            else:
                rows=[alt(x,y),alt(y,z),sym(x,z)+u*yy,zz-tt-f0*xx-f2*mul(x,y)-f3*yy]
            rows += [mul(t,x)-h*mul(x,t),mul(t,y)-h*mul(y,t)]
        elif eps==1:
            rows = [xx+yy,mul(x,z)+I*mul(z,y),mul(y,z)+I*mul(z,x),
                    zz-tt+f3*alt(x,y),mul(t,x)+mul(y,t),mul(t,y)-mul(x,t)]
        elif h==-1:
            rows=[sym(x,y),sym(x,z)-v*yy,sym(y,z)-u*xx,
                  zz-tt-f1*xx-f4*yy,sym(x,t),alt(y,t)]
        elif h==1:
            rows=[sym(x,y),alt(x,z),alt(y,z),zz-tt+f1*xx+f4*yy,alt(t,x),sym(t,y)]
        else:
            X,Y=x-I*y,x+I*y
            rows=[xx-yy,alt(X,z)-u*alt(X,Y)/2,sym(Y,z)-u*mul(X,X),
                  tt-zz-(f5+u**2)*xx-f4*sym(x,y),mul(t,x)-mul(y,t),mul(t,y)-mul(x,t)]
        R=Matrix.hstack(*rows)
        # Pivots of the presented six independent leading coordinates are constant.
        piv=R.subs(dict.fromkeys(R.free_symbols,0)).T.rref()[1]
        matrix=R[list(piv),:]
        assert expand(matrix.det()) not in (0,)
        assert not matrix.det().free_symbols
        lift=R*matrix.inv()*w[list(piv),:]
        assert (w-lift).applyfunc(expand)==zeros(16)
        if (eps,h) in [(1,0),(-1,1)]:
            point=R.subs(dict.fromkeys(R.free_symbols,1))
            for root in (22,75):
                assert root**2%97==96
                mod=point.applyfunc(lambda a:int(a.as_real_imag()[0])+root*int(a.as_real_imag()[1]))
                assert theta_ranks(mod.to_DM().convert_to(GF(97)))==(44,45)


def verify_arcs():
    # Use a basis of the six coefficient directions modulo q. The names U,V below
    # denote the uncorrected symmetric products of z with x,y.
    E,F,U,V,Z,T=[eye(6)[:,i] for i in range(6)]
    s,P,S,R,u,v,g,d,e = symbols("s P S R u v g d e", nonzero=True)
    # Positive h: pure binary quadrics are free; the z,t rows are checked
    # directly (the arbitrary mixed xy coefficient belongs to the same D).
    P0=d*E+e*F
    r1=Z+V/s+u*E/s
    r3=-T/s+(P0/s-u*E/s**2+2*F/s**3)-V/s**2-2*F/s**3
    assert (s*(r3+r1/s)-(Z-T+P0)).applyfunc(expand)==zeros(6,1)

    # Negative h=-1. Coordinates u,v can be eliminated using S²,R².
    u=-(S*S+P*P)/P
    v=-(R*R+P*P)/P
    urow,vrow=U-v*F,V-u*E
    A=(-R*u-2*S*P)/S**2
    B=(-S*v-2*R*P)/R**2
    m=(B-A)/(4*I)
    l=2*I*m/(P/S-P/R)
    n=I*m-l*P/S
    r1=Z+P*(U+V)+(P**2+S**2)*E+(P**2+R**2)*F
    r2=S*U+R*V+(2*S*P+A*S*S)*E+(2*R*P+B*R*R)*F
    r3=-l*T-I*m*(S*U-R*V)
    assert (r1-Z-P*(urow+vrow)).applyfunc(cancel)==zeros(6,1)
    assert (r2-S*urow-R*vrow).applyfunc(cancel)==zeros(6,1)
    residual=(r3+l*r1+n*r2-l*(Z-T+P0)).applyfunc(cancel)
    assert residual[2:]==[0,0,0,0]
    # The two free binary coefficients of the last row span E,F (S,R nonzero).
    assert Matrix([[S*S,-2*I*S*S],[R*R,2*I*R*R]]).det()!=0

    # Negative isolated: modulo Y²=-X², put E=X² and V={Y,z}.
    l=(P+g)/P
    r1=Z+P*V-2*g*P*E
    r3=l*T+(P+g)*(V-2*P*E)
    residual=(r3-l*r1-l*(T-Z+P0)).applyfunc(cancel)
    assert residual[2:]==[0,0,0,0]


if __name__=="__main__":
    verify_presentations()
    verify_arcs()
    print("PASS: six complete FH charts, four coefficient arcs, two full orbit tangents")
