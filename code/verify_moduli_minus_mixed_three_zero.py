"""Twisted ternary cubic at the normal annihilator, over QQ."""
from itertools import product
import sympy as sp


def cubic_slice(sigma):
    # 0=u; the two other letters span a chosen vector-space complement.
    words = list(product(range(3), repeat=3))
    v = dict(zip(words, sp.symbols("v:27")))
    equations = [v[i,j,k]-sum(sigma[l,k]*v[l,i,j] for l in range(3))
                 for i,j,k in words]
    equations.extend(v[0,i,j]-v[0,j,i] for i,j in product(range(3), repeat=2))
    equations.extend(v[0,0,i] for i in range(3))
    system = sp.linear_eq_to_matrix(equations,list(v.values()))[0]
    return words,sp.Matrix.hstack(*system.nullspace())


def main():
    words, basis = cubic_slice(sp.diag(1,-1,-1))
    horizontal = [words.index(w) for w in product((1,2), repeat=3)]
    assert basis[horizontal,:].is_zero_matrix
    words, basis = cubic_slice(sp.Matrix([[1,1,0],[0,1,0],[0,0,-1]]))
    assert basis[[words.index((0,1,i)) for i in range(3)],:].is_zero_matrix

    # The horizontal cyclic identity annihilates the two left and right pairings.
    j = sp.Matrix([[0,1],[-1,0]])
    f,g = sp.symbols("f:2"),sp.symbols("g:2")
    eq = [j[y,z]*f[x]-j[x,y]*g[z] for x,y,z in product(range(2),repeat=3)]
    assert sp.linear_eq_to_matrix(eq, f+g)[0].rank() == 4
    a,b,c,d = sp.symbols("a b c d")
    B=sp.Matrix([[b,c],[c,d]])
    assert (a*j).T*B.adjugate()*(a*j) == a**2*B
    print("PASS both normalizer types, horizontal cyclic identity and binary Gram identity")


if __name__ == "__main__":
    main()
