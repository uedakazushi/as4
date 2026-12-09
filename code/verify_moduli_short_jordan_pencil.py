"""Invariant scalar quartics and both triangular CY branches for the Jordan pencil."""
from itertools import product

import sympy as sp

from verify_moduli_square_zero_heisenberg_cy import WORDS


def block(weight, q):
    source = []
    kernel_rows = []
    for word in WORDS:
        terms = tuple(dict.fromkeys(word[j:] + word[:j] for j in range(4)))
        if (word != min(terms) or q**len(terms) != 1
                or sum(2*(i >= 2)-1 for i in word) != weight):
            continue
        v, acted = sp.zeros(256,1), sp.zeros(512,1)
        for j,term in enumerate(terms):
            v[WORDS.index(term)] = q**j
            for place,letter in enumerate(term):
                for n,action in enumerate(({0:2,1:3}, {1:2})):
                    if letter in action:
                        result = term[:place] + (action[letter],) + term[place+1:]
                        acted[256*n+WORDS.index(result)] += q**j
        source.append(v)
        kernel_rows.append(acted)
    if source:
        basis = sp.Matrix.hstack(*kernel_rows).nullspace()
        if basis:
            return sp.Matrix.hstack(*source) * sp.Matrix.hstack(*basis)
    return sp.zeros(256,0)


def check():
    spaces = {}
    for q,sizes in [(-1,(4,8,4)),(1,(4,6,6)),(sp.I,(1,10,3)),(-sp.I,(1,10,3))]:
        blocks = [block(w,q) for w in range(-4,5,2)]
        assert [b.cols for b in blocks] == [0,0,*sizes]
        spaces[q] = blocks[2:]
        coefficients = sp.symbols('u:'+str(sizes[0]))
        T = (blocks[2]*sp.Matrix(coefficients)).reshape(16,16)
        zz = sp.eye(16)[10,:]
        if q in (sp.I,-sp.I):
            assert T[1,:] == q*coefficients[0]*zz
        else:
            scale = 1 if q == -1 else -sp.Rational(1,2)
            assert T[5,:] == scale*coefficients[3]*zz
            T = T.subs(coefficients[3],0)
            if q == -1:
                assert T[1,:]+T[4,:] == -2*coefficients[1]*zz
                assert T[0,:].subs(coefficients[1],0) == coefficients[0]*zz
            else:
                assert T[4,:] == coefficients[2]*zz
                assert T[1,:] == -(coefficients[1]+coefficients[2])*zz
                assert T[0,:].subs({coefficients[1]:0,coefficients[2]:0}) == scale*coefficients[0]*zz
    base, linear, quadratic = spaces[-1]
    assert all(base[i,2] == -sp.LeviCivita(*w) for i,w in enumerate(WORDS))
    a,b,c,d,e,f,g,h,j,k,l,m = params = sp.symbols('a b c d e f g h j k l m')
    tensor = (base[:,2]+linear*sp.Matrix(params[:8])+quadratic*sp.Matrix(params[8:])).reshape(16,16)
    unit = sp.eye(16)
    alt = sp.Matrix.hstack(*[unit[:,4*i+j]-unit[:,4*j+i] for i in range(4) for j in range(i+1,4)])
    sym = sp.Matrix.hstack(*alt.T.nullspace())
    K = alt.T*tensor*alt
    assert K.det() == -4096
    mixed = sym.T*tensor*alt
    schur = (sym.T*tensor*sym-mixed*K.inv()*mixed.T).applyfunc(sp.expand)
    assert 4*h**2 in schur
    affine = {c:(b+e)/2, g:f/2, h:0, k:d*f/2}
    entries = list(schur.subs({h:0}))
    equations = [2*c-b-e,2*g-f,2*k-d*f, a*f-e*(b+e),e*(2*d+3*f),f*(2*d+3*f)]
    variables = (c,g,k,a,b,d,e,f)
    assert sp.groebner(entries,*variables,domain=sp.QQ) == sp.groebner(equations,*variables,domain=sp.QQ)
    R = (tensor*alt*K.inv()*2).subs(affine)
    x,y,z,t = sp.symbols('x y z t', commutative=False)
    words = sp.Matrix([p*q for p,q in product((x,y,z,t),repeat=2)])
    comm = lambda p,q: p*q-q*p
    L = (e-b)*z/2+(f-d)*t
    M = -f*z/2
    rows = [comm(x,y)-(L*x+x*L+M*y+y*M)/2-j*z*z-l*(z*t+t*z)/2-m*t*t,
            comm(x,z)+f*z*z/2,comm(x,t)-e*z*z-3*f*(z*t+t*z)/4,
            comm(y,z)-(b+e)*z*z/2-(d+f)*(z*t+t*z)/2,
            comm(y,t)+a*z*z+(3*b+e)*(z*t+t*z)/4+d*t*t,comm(z,t)]
    assert (R.T*words-sp.Matrix(rows)).applyfunc(sp.expand).is_zero_matrix
    z,t = sp.symbols('z t')
    X = sp.Matrix([-f*z*z/2, e*z*z+3*f*z*t/2])
    Y = sp.Matrix([(b+e)*z*z/2+(d+f)*z*t, -a*z*z-(3*b+e)*z*t/2-d*t*t])
    ideal = sp.groebner(equations[3:],a,b,d,e,f,z,t,domain=sp.QQ)
    w = (z,t)
    pbw = Y.jacobian(w)*X-X.jacobian(w)*Y-Y.jacobian(w).trace()*X+X.jacobian(w).trace()*Y
    assert all(ideal.reduce(poly.expand())[1] == 0 for poly in pbw)


    # Splitting the resonant weight in branch I removes its z^2 commutator tail.
    alpha,eps,H = sp.symbols('alpha eps H', nonzero=True)
    E = sp.Matrix([alpha*z,(-3*alpha+eps)*t])
    assert sp.expand((z*z*E).jacobian(w).trace()) == eps*z*z
    X, Y = z*E, t*E
    assert (Y.jacobian(w)*X-X.jacobian(w)*Y
            -Y.jacobian(w).trace()*X+X.jacobian(w).trace()*Y).applyfunc(sp.expand).is_zero_matrix
    I = sp.zeros(4)
    I[2,0] = I[3,1] = 1
    J = sp.zeros(4)
    J[2,1] = 1
    torus = sp.diag(0,1,0,1)-H*J/eps
    assert torus*I == I*torus and torus*torus == torus
    assert (-eps*torus/H).subs(eps,0) == J

    # In branch II the deformed derivation commutes with the polynomial Ore field.
    x = sp.Symbol('x')
    L0 = b*z/2+d*t
    tail = j*z*z+l*z*t+m*t*t
    Q = -a*z*z-3*b*z*t/2-d*t*t
    poly = (x,z,t)
    delta = sp.Matrix([x*L0+tail,z*L0-eps*tail,Q])
    derivation = sp.Matrix([z+eps*x,0,0])
    assert (delta.jacobian(poly)*derivation
            -derivation.jacobian(poly)*delta).applyfunc(sp.expand).is_zero_matrix


if __name__ == '__main__':
    check()
    print("PASS: all four scalar characters, reduced Schur locus and both CY Ore presentations.")
