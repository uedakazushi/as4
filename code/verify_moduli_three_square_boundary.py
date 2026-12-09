#!/usr/bin/env python3
"""Exact coefficient checks for the rank-three Schur boundary.

The all-parameter AS/Koszul proof is the colour-cocycle/complete-intersection
argument in thm:scalar-minus-ternary-three-squares, not a finite Hilbert test.
This script verifies that argument's quadratic tensors, a universal degree-four
top functional, the rank-three Gram block, and the previously undecided point.
Dependencies: Python 3, SymPy.  No external input or output files.
"""
from itertools import product
import json
import sympy as sp


def matrix(polynomials):
    result = sp.zeros(16, len(polynomials))
    for column, polynomial in enumerate(polynomials):
        for (i, j), coefficient in polynomial.items():
            result[4*i+j, column] += coefficient
    return result


def zero(value):
    return sp.cancel(sp.expand(value)) == 0


def main():
    a, b, c = sp.symbols('a b c', nonzero=True)
    parameters = (a, b, c)
    gamma = 1+a*b+b*c+c*a
    colours = ((1,1,1), (1,0,0), (0,1,0), (0,0,1))
    sigma = lambda g,h: (-1)**sum(g[i]*h[j] for i in range(3) for j in range(i))
    colours_all = tuple(product(range(2), repeat=3))
    add = lambda g,h: tuple((g[i]+h[i]) % 2 for i in range(3))
    assert all(sigma(g,h)*sigma(add(g,h),k) == sigma(h,k)*sigma(g,add(h,k))
               for g,h,k in product(colours_all,repeat=3))
    relations = []
    for coefficient, (i,j,k) in zip(parameters, ((1,2,3),(2,3,1),(3,1,2))):
        relations.append({(0,i):1,(i,0):1,(j,k):-coefficient,(k,j):coefficient})
    relations += [{(1,1):1,(2,2):-1}, {(2,2):1,(3,3):-1},
                  {(0,0):1,(1,1):-gamma}]
    R = matrix(relations)
    # This fixed minor is 1 at every parameter, not just generically.
    assert R.extract((1,2,3,5,15,0),range(6)).det() == -1
    twist = sp.diag(*[sigma(colours[i],colours[j]) for i,j in product(range(4),repeat=2)])
    twisted = twist*R
    assert all(twisted[4*i+j,k] == twisted[4*j+i,k]
               for i,j,k in product(range(4),range(4),range(6)))
    commutators = [{(i,j):1,(j,i):-1} for i in range(4) for j in range(i+1,4)]
    ci = [{(1,1):1,(2,2):1,(3,3):1,(0,0):-gamma},
          {(2,3):1,(0,1):a}, {(3,1):1,(0,2):b}, {(1,2):1,(0,3):c}]
    ci_dual = matrix(commutators+ci)
    assert all(zero(x) for x in twisted.T*ci_dual)
    dual_rows = (1,2,3,6,7,11,9,13,14,5)
    assert ci_dual.extract(dual_rows,range(10)).det() == 1
    # On the t=1, XYZ != 0 locus, the last three CI quadrics force these
    # three squares.  Their substitution in the first quadric gives -1.
    assert sp.expand(b*c+c*a+a*b-gamma) == -1

    # Quadratic relations in the *untwisted* dual E, where t is central.
    dual = [{(0,i):1,(i,0):-1} for i in range(1,4)]
    dual += [{(i,j):1,(j,i):1} for i in range(1,4) for j in range(i+1,4)]
    dual += [{(2,3):1,(0,1):a}, {(3,1):1,(0,2):b}, {(1,2):1,(0,3):c},
             {(1,1):1,(2,2):1,(3,3):1,(0,0):gamma}]
    dual_matrix = matrix(dual)
    assert all(zero(x) for x in R.T*dual_matrix)
    assert dual_matrix.extract(dual_rows,range(10)).det() == -1

    def phi(word):
        """Top functional normalized by phi(tXYZ)=1; abc*gamma is invertible."""
        word = tuple(map(int,word))
        counts = [word.count(i) for i in range(4)]
        sign = (-1)**sum(word[i] > word[j] > 0 for i in range(4) for j in range(i+1,4))
        if counts == [1,1,1,1]:
            return sp.Integer(sign)
        if any(count % 2 for count in counts):
            return sp.S.Zero
        if counts[0] == 4:
            value = (a*b+b*c+c*a)/(a*b*c*gamma)
        elif counts[0] == 2:
            i = next(i for i in range(1,4) if counts[i] == 2)
            value = -1/parameters[i-1]
        elif 4 in counts:
            i = counts.index(4)-1
            other = [parameters[j] for j in range(3) if j != i]
            value = (1+other[0]*other[1])/parameters[i]
        else:
            missing = next(i for i in range(1,4) if counts[i] == 0)
            value = parameters[missing-1]
        return sign*value

    words = tuple(product(range(4), repeat=4))
    assert all(zero(phi(word)-phi(word[-1:]+word[:-1])) for word in words)
    for position in range(3):
        for left in product(range(4),repeat=position):
            for right in product(range(4),repeat=2-position):
                for relation in dual:
                    assert zero(sum(coefficient*phi(left+pair+right)
                                    for pair,coefficient in relation.items()))
    top = sp.Matrix(16,16,lambda i,j:phi((i//4,i%4,j//4,j%4)))
    inputs = sp.zeros(16,6)
    for i in range(3):
        inputs[i+1,i] = 1
    for i,(j,k) in enumerate(((2,3),(3,1),(1,2))):
        inputs[4*j+k,i+3] = sp.Rational(1,2)
        inputs[4*k+j,i+3] = -sp.Rational(1,2)
    D = inputs.T*top*inputs
    P, K = sp.diag(-1/a,-1/b,-1/c), sp.diag(-a,-b,-c)
    expected = P.row_join(sp.eye(3)).col_join(sp.eye(3).row_join(K))
    assert all(zero(x) for x in D-expected)
    factor = sp.eye(3).row_join(-sp.diag(a,b,c))
    assert all(zero(x) for x in D-factor.T*P*factor)
    assert zero(P.det()+1/(a*b*c))
    # The factorization and nonzero 3x3 minor prove rank D=3 everywhere.
    assert all(phi((0,0,0,i)) == 0 for i in range(1,4))
    assert all(zero((phi((0,i,j,k))+phi((0,i,k,j)))/2)
               for i,j,k in product(range(1,4),repeat=3))

    # x'=i*x, y'=i*y, z'=i*z, v'=v identifies the old rank-three point.
    point_relations = [{(0,i):1,(i,0):1,(j,k):1,(k,j):-1}
                       for i,j,k in ((1,2,3),(2,3,1),(3,1,2))]
    point_relations += [{(0,0):1,(j,j):-1,(k,k):-1}
                        for i,j,k in ((1,2,3),(2,3,1),(3,1,2))]
    point = matrix(point_relations)
    change = sp.diag(1,sp.I,sp.I,sp.I)
    transformed = sp.kronecker_product(change,change)*R.subs({a:sp.I,b:sp.I,c:sp.I})
    assert point.rank() == transformed.rank() == point.row_join(transformed).rank() == 6
    assert gamma.subs({a:sp.I,b:sp.I,c:sp.I}) == -2
    print(json.dumps({
        'status':'PASS', 'coefficient_ring':'Q[a,b,c,(abc(1+ab+bc+ca))^-1]',
        'cocycle_identity':True, 'all_symbolic_twisted_relations_symmetric':True,
        'commutative_CI_dual_orthogonality':True, 'affine_nonzero_CI_obstruction':-1,
        'universal_top_functional':'phi(tXYZ)=1',
        'all_quadratic_dual_relations_annihilated_in_degree_four':True,
        'D_factorization':'[I,-diag(a,b,c)]^T diag(-1/a,-1/b,-1/c) [I,-diag(a,b,c)]',
        'D_nonzero_3_by_3_minor':'-1/(abc)', 'D_rank_everywhere':3,
        'F':0, 'g':[0,0,0], 'rank_three_point_parameters':['i','i','i'],
        'rank_three_point_gamma':-2, 'rank_three_point_relation_planes_equal':True,
        'AS_and_Koszul_input':'all-parameter colour-cocycle / quadratic complete-intersection proof',
        'scope':'Coefficient identities and point identification; no inference from finite Hilbert agreement.'
    },ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
