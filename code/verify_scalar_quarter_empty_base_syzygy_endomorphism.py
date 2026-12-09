#!/usr/bin/env python3
"""Formal cyclic coefficient identities excluding a self-adjoint rank-two companion."""
from itertools import product

import sympy as s


def verify(zeta):
    A,B,C = s.symbols('A B C')
    representatives = {'yyhz':A,'yyzh':B,'yhyz':C}
    values = {w[n:]+w[:n]:zeta**n*t for w,t in representatives.items() for n in range(4)}
    def twice_action(word):
        a,b = word
        terms = []
        if a=='z':
            terms.extend([('y'+b,1),(b+'y',-zeta)])
        if b=='z':
            terms.extend([(a+'y',1),('y'+a,zeta)])
        return terms
    def constraint(left,right):
        return s.expand(sum(c*values[w+right] for w,c in twice_action(left))
                        -sum(c*values[left+w] for w,c in twice_action(right)))
    assert twice_action('yz')==[('yy',1),('yy',zeta)]
    assert all(not twice_action(a+b) for a,b in product(('y','h'),repeat=2))
    equations = [constraint(left,right) for left,right in [('hz','zy'),('yh','zz'),('yz','zh')]]
    assert equations==[s.expand(f) for f in (zeta*(C-A),-(1+zeta)*(A+C),zeta*B+C)]
    matrix,_ = s.linear_eq_to_matrix(equations,[A,B,C])
    assert s.simplify(matrix.det())!=0


if __name__=='__main__':
    verify(s.I)
    verify(-s.I)
    print('Both primitive fourth roots: native pure-square row identities PASS')
