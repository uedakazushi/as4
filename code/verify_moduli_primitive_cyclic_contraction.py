"""Primitive scalar quartics with a cyclic contraction: the triangle and Hesse charts."""
from itertools import combinations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks


def restrictions(constants, p, q, weight):
    """Restrict the six ternary primitive necklaces of one character to E-perp."""
    g = {(j,j,j): c for j,c in enumerate(constants)}
    for word in product(range(3), repeat=3):
        if len(set(word)) == 3:
            g[word] = p if (word[1]-word[0]) % 3 == 1 else q
    cubic = sp.Matrix(3,9,lambda row,j: g.get((row,j//3,j%3),0))
    null = sp.Matrix.hstack(*cubic.nullspace())
    assert null.cols == 6
    columns = []
    for word in product(range(3), repeat=4):
        orbit = [word[j:]+word[:j] for j in range(4)]
        if len(set(orbit)) != 4 or word != min(orbit) or sum(word) % 3 != weight:
            continue
        form = sp.zeros(9)
        for j,(a,b,c,d) in enumerate(orbit):
            form[3*a+b,3*c+d] = sp.I**j
        residual = null.T*form*null
        columns.append([residual[a,b] for a,b in combinations(range(6),2)])
    matrix = sp.Matrix(columns).T
    return matrix[[j for j in range(matrix.rows) if any(matrix[j,:])],:]


def singular_cubics():
    r = sp.Symbol('r',nonzero=True)
    matrix = restrictions((0,0,0),1,r,0)
    assert matrix.shape == (5,6)
    minors = [sp.factor(matrix[:,cols].det()) for cols in combinations(range(6),5)]
    assert sp.factor(sp.gcd_list([sp.fraction(x)[0] for x in minors])) == r*r+1
    assert all(sp.Poly(sp.fraction(x)[1],r).is_monomial for x in minors)
    for constants in ((0,0,0),(0,1,0),(0,1,1)):
        for q in (sp.I,-sp.I):
            assert sum(restrictions(constants,1,q,j).rank() for j in range(3)) == 12
        # With one missing oriented triple, the cubic base cannot have polynomial Hilbert series.
        rels = (
            {(2,1):1}, {(1,1):constants[1],(0,2):1},
            {(2,2):constants[2],(1,0):1})
        n = 4
        rows = {w:j for j,w in enumerate(product(range(3),repeat=n))}
        entries, col = {}, 0
        for k in range(n-1):
            for a in product(range(3),repeat=k):
                for b in product(range(3),repeat=n-2-k):
                    for rel in rels:
                        for pair,value in rel.items():
                            entries[rows[a+pair+b],col] = value
                        col += 1
        matrix = sp.MutableSparseMatrix(3**n,col,entries)
        assert 3**n-matrix.to_DM().convert_to(sp.QQ).rank() > 15


def tangent():
    field = sp.GF(97)
    p,q = field(3),field(81)
    assert p*q*(p*p+q*q) == p+q and (p+q)**3+1 and p != q
    assert p*(p*p+3*q*q)-1
    for i in (field(22),field(75)):
        entries = {}
        def orbit(word, value):
            for j in range(4):
                a,b,c,d = word[j:]+word[:j]
                key = (4*a+b,4*c+d)
                entries[key] = entries.get(key,field.zero)+value*i**j
        for word in product(range(3),repeat=3):
            if len(set(word)) == 1:
                orbit((3,)+word,field.one)
            elif len(set(word)) == 3:
                orbit((3,)+word,p if (word[1]-word[0])%3 == 1 else q)
        z3,z4,z5 = -(1+i)*p*q,field.zero,p+q
        values = (i*(-p*z3-i*p*z4-p*p*z5),i*(-i*q*z3-q*z4+q*q*z5),
                  q*z3-p*z4+p*q*z5,z3,z4,z5)
        for j,amp in enumerate((1,2,3)):
            for w,v in zip(('0012','0021','0102','0111','0222','1122'),values):
                orbit(tuple((int(z)+j)%3 for z in w),v*field(amp))
        tensor = DomainMatrix.from_dok(entries,(16,16),field)
        piv = tensor.rref()[1]
        assert len(piv) == 6 and theta_ranks(tensor.extract(range(16),piv)) == (44,42)


if __name__ == '__main__':
    singular_cubics()
    tangent()
    print('PASS full six-dimensional phase fibres on all three singular cubics and both 18-dimensional tangents')
