"""Exhaust the four mixed-support Jordan lifts and verify the Weyl presentations."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

from verify_scalar_minus_one_odd_remaining_rank_five import signs

cross = list(product(range(2), (2, 3)))
pairs = list(combinations_with_replacement(range(4), 2))
skew = list(combinations(range(4), 2))
variables = sp.symbols("a:u")
a,b,c,d,e,f,g,h,i,j,k,l,m,n,o,p,q,r,S,t,u = variables


def odd(word, ratio=None):
    T = sp.diag(0,0,1,1 if ratio is None else ratio)
    if ratio is None:
        T[2,3] = 1
    return sum((-1)**z*T[word[z],w]*signs.get(word[:z]+(w,)+word[z+1:],0)
               for z,w in product(range(4), repeat=2))


def residual(A, binary, ratio=None):
    forms = []
    for v,w in cross:
        V = sp.zeros(4)
        V[v,w] = V[w,v] = 1
        forms.append(V)
    z = sp.diag(0,0,1,0)
    if ratio is not None:
        z = sp.zeros(4)
        z[2,3] = z[3,2] = 1
    L = sp.diag(A,binary)
    forms.extend((z,L))
    B = sp.Matrix([[V[x,y] for V in forms] for x,y in pairs])
    mixed = sp.Matrix([[(odd((x,y,v,w),ratio)+odd((y,x,v,w),ratio))/2 for v,w in skew] for x,y in pairs])
    ix = list(B.T.rref()[1])
    O = B[ix,:].inv()*mixed[ix,:]
    assert B*O == mixed
    G = sp.zeros(6)
    for coeff,(v,w) in zip(variables, combinations_with_replacement(range(6),2)):
        G[v,w] = G[w,v] = coeff
    W = B*G*B.T
    def entry(x,y,v,w):
        return W[pairs.index(tuple(sorted((x,y)))),pairs.index(tuple(sorted((v,w))))]
    K = sp.Matrix([[entry(x,w,y,v)-entry(x,v,y,w) for v,w in skew] for x,y in skew])
    E = O[:5,:5]
    K0 = K[:5,:5]*E.inv()
    M = G[5,:].col_join((E.T-K0*G[:5,:5]).row_join(-K0*G[:5,5]))
    return K[:,5], M


def eq(x,y):
    assert sp.cancel(x-y) == 0


def cubic_obstruction():
    X,Y,P,Q = coords = sp.symbols("X Y P Q")
    M = sp.Matrix([[sum(coords[z]*odd((z,v,mid,w)) for z in range(4))
                    for v,w in skew] for mid in range(4)])
    minors = [M.extract(rows,cols).det() for rows in combinations(range(4),2)
              for cols in combinations(range(6),2)]
    G = sp.groebner(minors,*coords)
    for z in (X,Y,P):
        assert G.reduce(z**2)[1] == 0
    at = M.subs({X:0,Y:0,P:0})
    assert at[2,0] == 2*Q and len([v for v in at if v!=0]) == 1


def jordan_cross():
    A,B = sp.symbols("A B")
    axis,M = residual(sp.diag(A,B),sp.Matrix([[0,1],[1,0]]))
    assert list(axis) == [-d+h,-f+j,k,-o+q,r,u]
    V = M.subs({h:d,f:0,o:1,r:0,k:0,j:0,q:1,u:0})
    N = (V[1:,:]-V[1:,2]*V[0,:]).applyfunc(sp.factor)
    assert list(N[0,:]) == [A*d,A*i,0,A*p,-A*m*t+A-2,0]
    eq(N[1,5],b-A*t/2)
    eq(N[4,0].subs({d:0,i:0,p:0}),b*m+1)


def jordan_square():
    A,B,H = sp.symbols("A B H", nonzero=True)
    axis,M = residual(sp.diag(A,B),sp.diag(0,1))
    assert list(axis) == [-d+h,j,-f,q,-o,-t]
    cut = {h:d,f:0,o:0,t:0,j:0,q:0,k:0,r:1}
    V = M.subs(cut)
    N = V[1:,:]-V[1:,3]*V[0,:]
    eq(N[0,5],A*(u*(m-p)+1))
    eq(N[0,1],A*(i-d))
    values = {c:d-B*e*u/2,i:d,l:m-B*n*u/2,p:m+1/u}
    for col in (0,1,2,5):
        eq(N[0,col].subs(values, simultaneous=True),0)
    Y = N.subs(values,simultaneous=True)
    eq(Y[2,5],u*(b*m-d**2))
    eq(Y[3,0]-Y[1,2],2*b*m-2*d**2-2)
    axis,M = residual(sp.Matrix([[0,H],[H,0]]),sp.diag(0,1))
    V = M.subs(cut)
    N = V[1:,:]-V[1:,3]*V[0,:]
    eq(N[0,5],H*u*(i-d))
    eq(N[0,1],H*(b-g))
    eq(N[4,1].subs({g:b,i:d}),b*m-d**2)
    eq(N[3,0]-N[1,2],2*b*m-2*d**2-2)
    Y = N.subs({u:0,a:b,c:d,g:b})
    eq(Y[1,5],-2*b)
    eq(Y[3,5],-2*d)
    eq(Y[4,5],-d-i)
    eq(Y[1,2].subs({b:0,d:0}),1)
    V = M.subs({**cut,r:0,H:1})
    assert list(V[0,:]) == [0,0,0,0,0,u]
    assert list(V[1,:5]) == [e*u/2,0,n*u/2,0,S*u/2-2]


def weyl_family():
    X,Y,Z,C = sp.symbols("X Y Z C",commutative=False)
    M = sp.Matrix([[X,Y],[Z,-X]])
    Kt = sp.Matrix([[1,0],[1,1]])
    rem = (M-sp.Matrix([[0,C],[0,0]]))*Kt*M-Kt
    expected = sp.Matrix([[X**2+Y*X+Y*Z-C*X-C*Z-1,C*X-C*Y+X*Y-Y*X+Y**2],
                          [Z*X-X*Z-X**2-1,X**2-X*Y+Z*Y-1]])
    assert (rem-expected).applyfunc(sp.expand).is_zero_matrix
    y = sp.Symbol("y",nonzero=True)
    for xi in (sp.I,-sp.I):
        z = 1-2/y
        uv = y**2/(xi*(1-y))
        eps = sp.Matrix([[0,1],[-1,0]])
        E = sp.Matrix([[0,1],[0,0]])
        F = xi*sp.Matrix([[1,y],[z,-1]])-uv*E
        H = -eps*F*eps.inv()*(sp.eye(2)+E).inv()
        for sign in (1,-1):
            eq((sp.eye(2)+sign*H).det(),y*(1+sign*xi)/(y-1))
        T = -(sp.eye(2)-H)*(sp.eye(2)+H).inv()
        # At the two roots of y²+4y-4 the normal element argument uses a
        # single eigenline. The nonzero off-diagonal entry rules out a scalar.
        eq(T.det(), -xi)
        eq(T.trace()**2 - 4*T.det(), 2*xi*(y**2+4*y-4)/y**2)
        eq(T[0, 1], -2*(1+xi)*(y-1)/y**2)
        b0 = sp.diag(-1/uv,-sp.Rational(1,2))
        a0 = sp.diag(1/uv,-sp.Rational(1,2))
        assert (T*b0*T.T-a0).applyfunc(sp.cancel).is_zero_matrix


if __name__ == "__main__":
    cubic_obstruction()
    jordan_cross()
    jordan_square()
    weyl_family()
    print("PASS: four native Jordan lifts, cubic obstruction, Weyl action, both square roots")
