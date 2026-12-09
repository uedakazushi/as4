"""Cyclic tensor blocks and closed one-sided spectra for one commutator."""
from itertools import product

import sympy as sp
from flint import fmpq

from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance


U = range(2)
P = range(2, 4)
PAIRS = list(product(U, P)) + [(2, 3)]
BASIS = [(-1, 0, 1)] + [(sign, i, j) for sign in (1, -1)
                          for i, j in PAIRS[:4]] + [(1, 2, 3), (-1, 2, 3)]
EPS = sp.Matrix([[0, 1], [-1, 0]])
J = sp.kronecker_product(EPS, EPS)
mu, nu, h, t = sp.symbols("mu nu h t")
e = sp.Matrix(sp.symbols("e:4"))
epsp = sp.diag(-1, 1, -1, 1)


def cyclic_blocks():
    half = sp.symbols("H:9")
    hankel = sp.Matrix(4, 4, lambda i, j: half[3*(i//2+j//2)+i%2+j%2])
    g = (hankel + h*J).row_join(e).col_join(e.T.row_join(sp.Matrix([[t]])))
    k = sp.diag(mu, nu, mu, nu)
    weight = [0, 0, mu, nu]

    def sym(a, b, c, d):
        left, right = tuple(sorted((a, b))), tuple(sorted((c, d)))
        if left in PAIRS and right in PAIRS:
            return g[PAIRS.index(left), PAIRS.index(right)]
        return 0

    def tensor(a, b, c, d):
        letters = [a, b, c, d]
        sign = 0 if len(set(letters)) != 4 else (-1)**sum(
            letters[i] > letters[j] for i in range(4) for j in range(i+1, 4))
        return sp.expand(sym(a, b, c, d)+sym(a, d, b, c)-sym(a, c, b, d)
                         + sign*(weight[a]-weight[b]+weight[c]-weight[d]))

    for a, b, c, d in product(range(4), repeat=4):
        assert tensor(a, b, c, d) == tensor(b, c, d, a)
    cross = (hankel+h*J).row_join(k*J).col_join((J*k).row_join(hankel-h*J))
    vec = sp.Matrix([[mu-nu, -2*h]])
    extra = e.row_join(sp.zeros(4, 1)).col_join(sp.zeros(4, 1).row_join(epsp*e))
    expected = sp.zeros(11)
    expected[0, 9:11] = vec
    expected[9:11, 0] = vec.T
    expected[1:9, 1:9] = cross
    expected[1:9, 9:11] = extra
    expected[9:11, 1:9] = extra.T
    expected[9:11, 9:11] = t*sp.eye(2)
    letters = BASIS+[(1, 0, 1)]+[(1, i, i) for i in range(4)]
    for i, (sign1, a, b) in enumerate(letters):
        for j, (sign2, c, d) in enumerate(letters):
            value = sp.expand(tensor(a,b,c,d)+sign1*tensor(b,a,c,d)
                              +sign2*tensor(a,b,d,c)+sign1*sign2*tensor(b,a,d,c))
            assert value == sp.expand(4*expected[i,j]) if i < 11 and j < 11 else value == 0
    return expected, hankel


def blocks_in_eigenbasis(form, hankel, first, second, x, y, z):
    blocks = ((x,y),(z,-x))
    m = sp.Matrix(4, 4, lambda i,j: blocks[i%2][j%2][i//2,j//2])
    target = J*m
    values = {hankel[i,j]: target[i,j] for i,j in product(range(4), repeat=2)}
    values.update({mu:first, nu:second, h:(first-second)/2})
    return form.subs(values)


def rank_equations(form):
    b = form[1:5,5:9]
    graph = form[5:9,5:9]*b.inv()
    direction = sp.Matrix([-form[0,10], form[0,9]])
    vector = form[1:9,9:11]*direction
    compatibility = (vector[4:8,:]-graph*vector[:4,:]).applyfunc(sp.factor)
    scalar = (direction.T*form[9:11,9:11]*direction
              -vector[4:8,:].T*b.inv()*vector[:4,:])[0]
    return compatibility, sp.factor(scalar)


def solve_linear(equations, variables):
    solutions = sp.solve(list(equations), variables, dict=True)
    return solutions[0] if solutions else {}


def monomial_quotient(form, x, y):
    images = (x,y,(1,0,0),(0,1,0))
    surviving = [(0,1),(1,2),(2,0),(2,2)]
    project = sp.Matrix([[images[i][a]*images[j][b]+sign*images[j][a]*images[i][b]
                          for sign,i,j in BASIS] for a,b in surviving])
    assert (project*form).applyfunc(sp.factor).is_zero_matrix


def one_sided(form, hankel):
    one = sp.Integer(1)
    zero = sp.zeros(2)
    lower = sp.Matrix([[0,0],[1,0]])
    a,b = sp.symbols("a b")
    # Opposite sign for h interchanges p and q. Complex conjugacy exchanges ±i.
    for r, y, z in [(nu,zero,zero),(sp.I,a*lower,b*lower)]:
        val = (1+r)/2
        matrix = blocks_in_eigenbasis(form,hankel,one,r,sp.diag(val,-val),y,z)
        eq, scalar = rank_equations(matrix)
        sol = solve_linear(eq,[e[0],e[1]])
        assert set(sol) == {e[0],e[1]}
        sol.update(solve_linear([scalar.subs(sol)], [t]))
        assert t in sol
        monomial_quotient(matrix.subs(sol), (e[2]/(1-r),-e[3]/(1-r),0), (0,0,1))

    matrix = blocks_in_eigenbasis(form,hankel,one,-one,lower,zero,zero)
    eq, scalar = rank_equations(matrix)
    sol = solve_linear(eq,[e[2],e[3]])
    assert sol == {e[2]:0,e[3]:0}
    sol.update(solve_linear([scalar.subs(sol)], [t]))
    assert sol[t] == 0
    monomial_quotient(matrix.subs(sol), (0,0,0), (-e[0]/2,e[1]/2,1))

    matrix = blocks_in_eigenbasis(form,hankel,one,-one,zero,zero,zero)
    eq, scalar = rank_equations(matrix)
    assert eq.is_zero_matrix and sp.factor(scalar-8*(t-e[0]*e[3]+e[1]*e[2])) == 0
    normal = matrix.subs(dict(zip(e,(1,0,0,1)))).subs(t,1)
    rels = []
    for column in normal.columnspace():
        row = {}
        for (sign,i,j), value in zip(BASIS,column):
            row[i,j] = row.get((i,j),0)+value
            row[j,i] = row.get((j,i),0)+sign*value
        rels.append({word:fmpq(int(value)) for word,value in row.items() if value})
    image = [{i:fmpq(1)} for i in range(4)]
    dim2,image = advance(4,1,image,rels)
    dim3,_ = advance(dim2,4,image,rels)
    assert (dim2,dim3) == (10,22)


if __name__ == "__main__":
    matrix, hankel = cyclic_blocks()
    one_sided(matrix, hankel)
    print("PASS: native 16 by 16 cyclic contraction, all one-sided quotients, dimensions 10 and 22")
