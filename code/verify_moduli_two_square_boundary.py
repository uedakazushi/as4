#!/usr/bin/env python3
"""Two-square transverse family: boundary, dimension and singular Gram blocks.

All-parameter AS regularity is supplied by the manuscript's independent
two-square and three-square theorems.  This script checks the coefficient
identities, the whole boundary curve and exact finite sample certificates;
it does not infer AS regularity from finite Hilbert data.

Dependencies: Python 3, SymPy and the repository's exact linear algebra.
"""
from itertools import product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import relation_matrix, build_tangent_data
from verify_moduli_singular_schur_candidate import word_multiples


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).rank()


def null(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ).nullspace().to_Matrix()


def family(a, b, c, kappa, u):
    """Ordered generators are (v,x,y,z)."""
    gamma = 1 + (a+b)*c + kappa*a*b
    return relation_matrix([
        {(0,1):1,(1,0):1,(2,3):-a,(3,2):a},
        {(0,2):1,(2,0):1,(3,1):-b,(1,3):b},
        {(0,3):1,(3,0):1,(1,2):-c,(2,1):c},
        {(1,1):1,(2,2):-1},
        {(3,3):1,(1,1):-kappa,(1,2):-u,(2,1):u},
        {(0,0):1,(1,1):-gamma,(1,2):-a*b*u,(2,1):a*b*u},
    ])


def gram_coefficients(a, b, c, kappa, u):
    s = a+b
    alpha = 1+s*c
    gamma = alpha+kappa*a*b
    delta = u**2*alpha**2+kappa*gamma*c**2
    # Normalize lambda=Psi(t,X,Y,Z)=1.
    f = -u*gamma/delta
    h = kappa*u/delta
    p = -(s*u**2*alpha+kappa*c*gamma)/delta
    d = (s*u**2*alpha+kappa*c*(gamma-1))/(a*b*delta)
    return alpha, gamma, delta, f, h, p, d


def symbolic_checks():
    a,b,c,kappa,u = sp.symbols('a b c kappa u', nonzero=True)
    alpha,gamma,delta,f,h,p,d = gram_coefficients(a,b,c,kappa,u)
    equations = [
        1+c*p+u*f+u*a*b*h,
        c*h+u*p+u*a*b*d,
        kappa*p+gamma*d-(a+b)/(a*b),
        kappa*f+gamma*h,
        f+a*b*h+u*alpha/delta,
        -c*p-1+u**2*alpha/delta,
    ]
    assert all(sp.cancel(value) == 0 for value in equations)
    coefficients = sp.Matrix([[c,0,u,u*a*b],
                              [u,u*a*b,0,c],
                              [kappa,gamma,0,0],
                              [0,0,kappa,gamma]])
    assert sp.expand(coefficients.det()-delta) == 0
    R = family(a,b,c,kappa,u)
    assert R.extract([1,2,3,10,15,0], range(6)).det() == -1
    # At u=0 and kappa=r^2, z=r*z' gives the three-square family.
    r = sp.symbols('r', nonzero=True)
    diagonal = sp.diag(1,1,1,r)
    moved = sp.kronecker_product(diagonal,diagonal)*family(a,b,c,r**2,0)
    target = family(a*r,b*r,c/r,1,0)
    scales = sp.diag(1,1,r,1,r**2,1)
    assert (moved-target*scales).applyfunc(sp.expand) == sp.zeros(16,6)
    # This regular curve has delta=s^2+2; its origin is the rank-three seed.
    s = sp.symbols('s')
    curve = family(sp.I,sp.I,sp.I,1,s)
    assert sp.expand(gram_coefficients(sp.I,sp.I,sp.I,1,s)[2]-(s**2+2)) == 0
    seed = family(-1,-1,-1,1,0)
    seed[5,5] = -2  # Canonical seed has v^2=2x^2, not q=x^2.
    endpoint_map = sp.diag(-sp.I,1,1,1)
    mapped = sp.kronecker_product(endpoint_map,endpoint_map)*curve.subs(s,0)
    assert (mapped-seed*sp.diag(-sp.I,-sp.I,-sp.I,1,1,-1)).applyfunc(sp.expand) == sp.zeros(16,6)


def exact_top(R):
    dual = null(R.T).T
    assert dual.shape == (16,10)
    q3 = null(word_multiples(dual,4,3).T)
    assert q3.shape == (4,64)
    q4 = null(word_multiples(dual,4,4).T)
    assert q4.shape == (1,256)
    assert q4[0,27] != 0
    q4 /= q4[0,27]
    M = sp.Matrix(16,16,list(q4))
    assert M == M.T
    assert all(M[4*a+b,4*c+d] == M[4*d+a,4*b+c]
               for a,b,c,d in product(range(4),repeat=4))
    assert rank(M) == 6
    return q4, M


def sample_check(parameters, expected_rank, tangent=False):
    a,b,c,kappa,u = map(sp.Rational, parameters)
    alpha,gamma,delta,f,h,p,d = gram_coefficients(a,b,c,kappa,u)
    assert a*b*u*delta != 0
    R = family(a,b,c,kappa,u)
    q4,M = exact_top(R)
    word = lambda w: q4[0,sum(letter*4**(3-i) for i,letter in enumerate(w))]
    assert word((0,0,0,0)) == d
    assert [word((0,0,0,i)) for i in range(1,4)] == [0,0,h]
    P = sp.diag(-1/a,-1/b,p)
    assert sp.Matrix(3,3,lambda i,j:word((0,0,i+1,j+1))) == P
    for i,j,k in product(range(1,4),repeat=3):
        expected = (f if (i,j,k)==(3,3,3) else 0)+sp.LeviCivita(i-1,j-1,k-1)
        assert word((0,i,j,k)) == expected
    basis = sp.zeros(16,6)
    for i in range(3):
        basis[i+1,i] = 1
    for j,(x,y) in enumerate([(2,3),(3,1),(1,2)]):
        basis[4*x+y,j+3] = sp.Rational(1,2)
        basis[4*y+x,j+3] = -sp.Rational(1,2)
    D = basis.T*M*basis
    assert D == P.row_join(sp.eye(3)).col_join(sp.eye(3).row_join(sp.diag(-a,-b,-c)))
    assert rank(D) == expected_rank
    assert f != 0 or h != 0
    symmetric = sp.Matrix.hstack(*[M[:,4*i+j]+M[:,4*j+i]
                                  for i in range(4) for j in range(i,4)])
    assert rank(symmetric) == 6
    result = {'parameters':list(map(str,parameters)), 'D_rank':expected_rank,
              'common_missing_dimension':2,'F_ZZZ':str(f),'g_Z':str(h),
              'delta':str(delta)}
    if tangent:
        symbols = sp.symbols('a b c kappa u')
        universal = family(*symbols)
        values = dict(zip(symbols,[a,b,c,kappa,u]))
        derivatives = [universal.diff(t).subs(values) for t in symbols]
        data = build_tangent_data(R,derivatives,coefficient_domain=sp.QQ)
        dimensions = {key:rank(data[key]) for key in ['mu','theta','orbit']}
        dimensions['orbit_and_parameters'] = rank(data['orbit'].row_join(data['parameters']))
        result['tangent_ranks'] = dimensions
        assert dimensions == {'mu':44,'theta':39,'orbit':15,'orbit_and_parameters':19}
    return result


def main():
    symbolic_checks()
    samples = [sample_check([1,2,3,5,7],4,True),
               sample_check([1,1,sp.Rational(-1,2),1,1],3),
               sample_check([1,1,0,0,1],4)]
    print(json.dumps({'status':'PASS','symbolic_identities':6,
        'boundary_curve':'(i,i,i,1,s), Delta=s^2+2',
        'image_dimension_from_proven_fibers':19,
        'samples':samples,
        'scope':'Algebraic identities and exact finite certificates only; all-parameter AS regularity and Y containment use the manuscript proofs.'},
        ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
