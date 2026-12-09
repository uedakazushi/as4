"""Exact CY rank-six charts for the two matrix hyperplanes."""
from itertools import combinations, product

import sympy as sp

from verify_moduli_scalar_sections import cyclic_basis
from verify_moduli_short_unipotent_spaces import models, stacked_actions


def flattening(generators, parameters):
    basis = cyclic_basis(-1)
    tensors = []
    for degree in (3, 4):
        block = [t for t in basis if sum(i >= 2 for i in next(iter(t))) == degree]
        kernel = stacked_actions(block, generators).nullspace()
        assert len(kernel) == 4
        for column in kernel:
            tensors.append({w: c*h for t,c in zip(block,column) for w,h in t.items()})
    entries = [sp.LeviCivita(*word) + sum(p*t.get(word,0) for p,t in zip(parameters,tensors))
               for word in product(range(4), repeat=4)]
    return sp.Matrix(16,16,entries)


def schur_ideal(matrix, parameters):
    identity = sp.eye(16)
    alternating = sp.Matrix.hstack(*(identity[:,4*i+j] - identity[:,4*j+i]
                                     for i,j in combinations(range(4),2)))
    symmetric = sp.Matrix.hstack(*alternating.T.nullspace())
    pivot = alternating.T*matrix*alternating
    assert pivot.det() == -4096
    mixed = symmetric.T*matrix*alternating
    residual = symmetric.T*matrix*symmetric - mixed*pivot.inv()*mixed.T
    return sp.groebner(list(residual.applyfunc(sp.expand)), *parameters, domain=sp.QQ)


def check(name, generators):
    parameters = sp.symbols('a b c d e f g h')
    a,b,c,d,e,f,g,h = parameters
    matrix = flattening(generators,parameters)
    ideal = schur_ideal(matrix,parameters)
    if name == 'trace-zero hyperplane':
        zeros = {z:0 for z in (a,b,c,d,f)}
        assert all(p.subs(zeros) == 0 for p in ideal)
        assert all(ideal.reduce(z**4)[1] == 0 for z in zeros)
        return

    assert ideal == sp.groebner([b-2*c,f], *parameters, domain=sp.QQ)
    # The homogeneous quadratic relations are the six independent columns.
    matrix = matrix.subs({b:2*c, f:0})
    pairs = list(product(range(4),repeat=2))
    up = [i for i,(j,k) in enumerate(pairs) if j < k]
    down = [i for i,(j,k) in enumerate(pairs) if j > k]
    columns = matrix[:,up]
    assert columns[down,:].det().is_nonzero
    relations = (columns*columns[down,:].inv()).applyfunc(sp.expand)
    for index,(i,j) in enumerate(pairs[k] for k in down):
        commutator = sp.eye(16)[:,4*i+j] - sp.eye(16)[:,4*j+i]
        if j:
            assert relations[:,index] == commutator
        else:
            extra = relations[:,index] - commutator
            assert all(extra[k] == 0 for k,(p,q) in enumerate(pairs) if p == 0 or q == 0)


if __name__ == '__main__':
    for name, generators in models():
        if 'hyperplane' in name:
            check(name, generators)
    print('PASS: both reduced Schur loci and the three commuting Ore-base generators')
