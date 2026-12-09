"""Cubic ranks on the two-square linear boundary, using rational word spaces."""
from itertools import product
import sympy as sp

x, y, z = range(3)
words = list(product(range(3), repeat=3))


def multiply(left, right):
    terms = {}
    for word, a in left.items():
        for tail, b in right.items():
            terms[word+tail] = terms.get(word+tail, 0) + a*b
    return terms


def bracket(left, right):
    forward = multiply(left, right)
    for word, c in multiply(right, left).items():
        forward[word] = forward.get(word, 0)-c
    return forward


def column(terms):
    return sp.Matrix([terms.get(word, 0) for word in words])


def verify_cubics():
    X, Y, Z = [{(i,): 1} for i in (x, y, z)]
    yz, zx, xy = bracket(Y, Z), bracket(Z, X), bracket(X, Y)
    Ax, Ay, Cx, Cy, Nx, Ny = [column(bracket(L, R)) for L, R in
                               [(yz, X), (zx, Y), (zx, X), (yz, Y), (xy, X), (xy, Y)]]
    square = {(x, x): 1, (y, y): -1}
    Pz = column(bracket(multiply(X, X), Z))
    for other, coeff in [(x, 1), (y, -1)]:
        row = {(z, x): 1, (other, z): coeff}
        ideal = sp.Matrix.hstack(*(column(v) for rel in (square, row) for letter in (X, Y, Z)
                                   for v in (multiply(rel, letter), multiply(letter, rel))))
        assert ideal.rank() == 12
        assert ideal.row_join(Pz).rank() == 12
        assert ideal.row_join(sp.Matrix.hstack(Ax, Ay, Cx, Cy, Nx, Ny)).rank() == 18

        # Columns indexed by the entries of Jx=-mx+ay and Jy=-bx+my.
        a, m, b = sp.symbols('a m b')
        jh = {(x,): -m, (y,): a}
        jk = {word: coeff*v for word, v in (jh if other == x else {(x,): -b, (y,): m}).items()}
        z2 = multiply(Z, Z)
        total = column(multiply(z2,jh))+column(multiply(jk,z2))
        for part in (jh,jk):
            total -= column(multiply(Z,multiply(part,Z)))
        flat = sp.Matrix.hstack(*(column(v) for v in (multiply(Z,row),multiply(row,Z))))
        kernel = sp.Matrix.hstack(flat,total.jacobian([a,m,b])).nullspace()
        projected = sp.Matrix.hstack(*(v[2:,:] for v in kernel))
        expected = sp.Matrix([0,0,1]) if other == x else sp.Matrix([0,1,0])
        assert projected.columnspace() == [expected]

    negative = {(z,x):1,(x,z):-1,(x,x):1}
    ideal = sp.Matrix.hstack(*(column(v) for rel in (square,negative) for letter in (X,Y,Z)
                               for v in (multiply(rel,letter),multiply(letter,rel))))
    assert ideal.row_join(sp.Matrix.hstack(Pz,Ax,column(bracket(Y,multiply(Z,Z))))).rank() == 15
    assert sp.Matrix.hstack(Cx,Cy,Nx,Ny).rank()==4


def verify_one_z_equations():
    H, I, K, L = sp.symbols('H I K L', nonzero=True)
    a, m, ell = sp.symbols('a m ell')
    s1, s2, t1, t2 = sp.symbols('s1 s2 t1 t2')
    h, k = sp.Matrix([H,I]), sp.Matrix([K,L])
    S, T = sp.Matrix([s1,s2]), sp.Matrix([t1,t2])
    X, JX = sp.Matrix([1,0]), sp.Matrix([-m,a])
    def binary(left,right):
        return sp.Matrix([left.dot(right),left[0]*right[1],left[1]*right[0]])
    P = sp.Matrix([1,0,0])
    left = binary(S,k)+binary(X,JX)+ell*P
    right = binary(h,T)+binary(JX,X)-ell*P
    middle = S*h.T+k*T.T-JX*X.T-X*JX.T
    assert list(left[1:]) == [s1*L+a,s2*K]
    assert list(right[1:]) == [H*t2,I*t1+a]
    nonaxial = {s1:-a/L,t1:-a/I,s2:0,t2:0}
    assert sp.factor(middle[0,1].subs(nonaxial)) == -a*(I+L)/L
    balanced = {K:-H,L:-I}
    assert sp.factor(middle[0,0].subs(nonaxial).subs(balanced)-2*(m+a*H/I)) == 0
    assert JX.subs(m,-a*H/I) == a*h/I
    axial = {I:0,a:0,s1:0,t2:0}
    assert middle[0,0].subs(axial) == K*t1+2*m
    assert middle[1,0].subs(axial) == H*s2+L*t1

    # In the last balanced branch, Q reduces to {b_0,x} in the binary ring.
    # Record x^2=y^2 by identifying adjacent equal pairs in degree three.
    A, B, C = sp.symbols('A B C')
    pure = {(x,y):A, (y,x):B, (x,x):C}
    total = column(multiply(pure,{(x,):1}))+column(multiply({(x,):1},pure))
    binary_rel = {(x,x):1,(y,y):-1}
    multiples = sp.Matrix.hstack(*(column(v) for i in (x,y)
        for v in (multiply(binary_rel,{(i,):1}),multiply({(i,):1},binary_rel))))
    predicted = column({(x,y,x):A+B,(x,x,y):A+B,(x,x,x):2*C})
    assert multiples.row_join(total-predicted).rank() == multiples.rank()
    assert multiples.row_join(predicted.jacobian([A,C])).rank() == multiples.rank()+2


def verify_word_classes():
    # Enumerate the binomial equivalence classes of several short witness words.
    for gaps in product((3,4), repeat=3):
        source = ''.join('Y'+'z'*count for count in gaps)
        seen, pending = {source}, [source]
        labels = [i+1 for i,c in enumerate(source) if c=='Y']
        while pending:
            current = pending.pop()
            positions = [i for i,c in enumerate(current) if c in 'XY']
            assert [i+(current[i]=='Y') for i in positions] == labels
            assert all(j-i >= 3 for i,j in zip(positions,positions[1:]))
            for i in range(len(current)-1):
                pair = current[i:i+2]
                if pair in ('zX','Yz'):
                    changed = current[:i]+('Yz' if pair=='zX' else 'zX')+current[i+2:]
                    if changed not in seen:
                        seen.add(changed)
                        pending.append(changed)


if __name__ == '__main__':
    verify_cubics()
    verify_one_z_equations()
    verify_word_classes()
    print('PASS cubic ranks, one-z identities, double-z kernels, and independent long-gap word classes')
