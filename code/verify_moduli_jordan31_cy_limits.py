"""The three torus degenerations of the principal CY sources, in all 256 words."""
from itertools import permutations

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_jordan31_cy import WORDS, invariant_basis
from verify_moduli_nil22_retwists import theta_ranks


def check_limit(basis, row):
    s,p,r,u,v = sp.symbols("s p r u v", nonzero=True)
    unit = sp.eye(4)
    x,y,z,t = [unit[:,j] for j in range(4)]
    if row == 1:
        X,W,V,T = x+s*(y+t), x+2*s*y+2*s**2*z, x+s*(y-t), x
        rate = 2
        order = 4
        symmetric = 4*s+2*s**2
        tail = 24*s
        expected = [0,4,0,0, 48,0,0,0,-24,0, 0,72,0,24,0,-24, 96,0]
        weights = [1,2,1,0]
    elif row == 3:
        X,W,V,T = x, x+s*(y+p*t), x+2*s*y+2*s**2*z, t
        rate = r
        order = 3
        symmetric = u*s**3
        tail = -8*p*r*s**2+v*s**3
        expected = [0,2,0,0, 0,4*r,-4*r,2*r,0,-8*p**2*r,
                    0,-3*r**2,0,0,0,-4*p*r**2+v, 0,2*(r**3-3*u)]
        weights = [0,1,2,1]
    else:
        X,W,V,T = x, x+s*y, x+2*s*(y+t)+2*s**2*z, t
        rate = 2
        order = 3
        symmetric = -2*s-s**2/2
        tail = 12*s+3*s**2
        expected = [0,2,0,0, 0,12,0,0,12,0, 0,-36,-72,0,0,20, 0,64]
        weights = [0,1,2,2]
    frame = sp.Matrix.hstack(X,W,V,T)
    N = sp.zeros(4)
    N[0,1] = N[1,2] = 1
    marking = (frame*(s*sp.diag(*weights))*frame.inv()).applyfunc(sp.cancel)
    assert marking.subs(s,0) == N
    vectors = [X,W,V]
    normal_weights = [1,0,-1]
    cubic = sp.zeros(64,1)
    for i,j,k in permutations(range(3)):
        power = normal_weights[j]+2*normal_weights[k]
        scalar = sum(sp.binomial(power,n)*(rate*s)**n for n in range(order+1))
        cubic += (sp.LeviCivita(i,j,k)+symmetric)*scalar*sp.kronecker_product(
            vectors[i],vectors[j],vectors[k]
        )
    if row == 4:
        cubic += tail*sp.kronecker_product(W,W,W)
    raw = sp.kronecker_product(T,cubic)
    tensor = sp.zeros(256,1)
    for index,word in enumerate(WORDS):
        tensor[index] = sum((-1)**j * raw[WORDS.index(word[j:]+word[:j])] for j in range(4))
    if row != 4:
        WT,TW = sp.kronecker_product(W,T),sp.kronecker_product(T,W)
        tensor += tail*(sp.kronecker_product(WT,WT)-sp.kronecker_product(TW,TW))
    tensor = tensor.applyfunc(sp.expand)
    for j in range(order):
        assert tensor.applyfunc(lambda f:f.coeff(s,j)).is_zero_matrix
    limit = tensor.applyfunc(lambda f:f.coeff(s,order))
    assert (limit-basis*sp.Matrix(expected)).applyfunc(sp.expand).is_zero_matrix
    if row == 3:
        L,M = sp.symbols("L M")
        shift = sp.eye(4)
        shift[0,1],shift[0,3] = L,M
        two = sp.kronecker_product(shift,shift)
        moved = (two*limit.reshape(16,16)*two.T).reshape(256,1)
        pivots = basis.T.rref()[1]
        coordinates = basis.extract(pivots,range(18)).inv()*moved.extract(pivots,[0])/2
        assert sp.expand(coordinates[11]+3*r**2/2-L*r) == 0
        assert sp.expand(coordinates[13]-4*M*r) == 0
    else:
        exterior = sp.Matrix.hstack(*[sp.eye(16)[:,4*i+j]-sp.eye(16)[:,4*j+i]
                                      for i in range(4) for j in range(i+1,4)])
        relations = sp.kronecker_product(sp.eye(4),(-N/4).exp())*limit.reshape(16,16)*exterior
        assert theta_ranks(DomainMatrix.from_Matrix(relations).convert_to(sp.QQ)) == (44,43)


if __name__ == "__main__":
    basis = sp.Matrix.hstack(*invariant_basis())
    for row in (1,3,4):
        check_limit(basis,row)
    print("PASS: three full torus degenerations, dense third row, and two exact 17-dimensional tangents.")
