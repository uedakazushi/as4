"""Exact classification of the CY regular-Jordan sources and a component tangent.

The independent cyclic-kernel construction uses homogeneous orbit coordinates.
All polynomial identities are checked over Q; the tangent is computed at one
rational member of branch II after the regular unipotent twist.
"""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from moduli_tangent import build_tangent_data


PAIRS = list(product(range(4), repeat=2))
WORDS = list(product(range(4), repeat=4))
l, a, u, b, c, d, e, f, g, h = sp.symbols("l a u b c d e f g h")
volume, other = sp.symbols("volume other")
BY_WEIGHT = [(), (l,), (a, u), (b, c), (d, e, f), (g, h), (volume, other)]


def rotations(word):
    return tuple(dict.fromkeys(word[i:] + word[:i] for i in range(4)))


def cyclic_source():
    orbits = [rotations(w) for w in WORDS if w == min(rotations(w)) and len(rotations(w)) % 2 == 0]
    tensor = sp.zeros(16)
    for n, coords in enumerate(BY_WEIGHT):
        support = [o for o in orbits if sum(o[0]) == n]
        if not support:
            assert not coords
            continue
        targets = {w: i for i, w in enumerate(w for w in WORDS if sum(w) == n - 1)}
        deriv = sp.zeros(len(targets), len(support))
        for j, orbit in enumerate(support):
            for sign, word in enumerate(orbit):
                for pos, letter in enumerate(word):
                    if letter:
                        lower = word[:pos] + (letter - 1,) + word[pos + 1:]
                        deriv[targets[lower], j] += (-1)**sign
        basis = deriv.nullspace()
        assert len(basis) == len(coords)
        for variable, vector in zip(coords, basis):
            for orbit, coefficient in zip(support, vector):
                for index, word in enumerate(orbit):
                    tensor[PAIRS.index(word[:2]), PAIRS.index(word[2:])] += (-1)**index * variable * coefficient
    leading = tensor.diff(volume)
    assert all(leading[PAIRS.index(w[:2]), PAIRS.index(w[2:])] == -sp.LeviCivita(*w) for w in WORDS)
    assert tensor.diff(other)[0, 15] == 1
    return tensor.subs({volume: 1, other: 0})


def pair_bases():
    squares, exterior = [], []
    standard = sp.eye(16)
    for i, j in PAIRS:
        if i > j:
            continue
        x = standard[:, PAIRS.index((i, j))]
        y = standard[:, PAIRS.index((j, i))]
        squares.append(x if i == j else x + y)
        if i < j:
            exterior.append(x-y)
    return sp.Matrix.hstack(*squares), sp.Matrix.hstack(*exterior)


def reduced_equations(equations, substitutions):
    result = set()
    for equation in equations:
        reduced = sp.factor(equation.subs(substitutions, simultaneous=True))
        if reduced:
            result.add(sp.Poly(reduced).monic().as_expr())
    return result


def check_schur(tensor):
    sym, alt = pair_bases()
    k = alt.T * tensor * alt
    assert k.det() == -4**6
    m = sym.T * tensor * alt
    schur = (sym.T * tensor * sym - m * k.inv() * m.T).applyfunc(sp.factor)
    assert schur[4,4] == 2*g*h
    assert sp.expand(schur[0,5] - e*(4*g+3*h)/4) == 0
    equations = list(schur)
    strata = (
        ({g:0,e:0,d:-9*h**2/2,f:-3*h**2/2,a:h*(-8*b-16*c+27*h**3)/4},
         (h*(b-c), 12*l*h-8*b**2-4*b*c+27*(b-c)*h**3)),
        ({h:0,e:0,d:-35*g**2/2,f:-5*g**2/2,a:g*(4*b-20*c-25*g**3)/4},
         (g*(3*b-50*g**3),10*l*g-4*b**2-2*b*c+125*b*g**3-50*c*g**3-625*g**6)),
        ({g:0,h:0,d:-3*e/8,f:-e/8,a:-3*e**2/64},
         (e**2,3*u*e-16*b**2-8*b*c)),
    )
    for substitutions, expected in strata:
        assert reduced_equations(equations, substitutions) == reduced_equations(expected, {})
        # These three Schur entries successively recover d, f, a with
        # nonzero constant leading coefficient on all three charts.
        prior = {var: value for var, value in substitutions.items() if var in (g,h,e)}
        for entry, var in [((0,6),d), ((0,7),f), ((0,4),a)]:
            linear = sp.expand(schur[entry].subs(prior))
            assert not linear.coeff(var).free_symbols and linear.coeff(var) != 0
            assert sp.expand(linear.subs(var,substitutions[var])) == 0
            prior[var] = substitutions[var]
    return alt


def literature_identification(tensor):
    # Pym, equations (12) and (14), in the basis x0,...,x3.
    # Changing the eigenvalue of X on x0 to s produces R(3,s).
    s = sp.Symbol("s")
    sym_pairs = [(i,j) for i,j in PAIRS if i <= j]
    multi = sp.zeros(10,16)
    for column,(i,j) in enumerate(PAIRS):
        for k in range(i+1):
            row = sym_pairs.index(tuple(sorted((i-k,j))))
            multi[row,column] += 4**k * sp.expand_func(sp.binomial(j+s,k))
    jordan = sp.Matrix(4,4,lambda i,j: int(i+1 == j))
    log = jordan - 2*jordan**2 + sp.Rational(16,3)*jordan**3
    p = sp.Matrix.hstack(*(log**(3-i)*sp.eye(4)[:,3] for i in range(4)))
    point = {l:sp.Rational(1325,18),a:-sp.Rational(655,12),u:0,b:sp.Rational(50,3),
             c:13,d:-sp.Rational(35,2),e:0,f:-sp.Rational(5,2),g:1,h:0}
    static = multi.subs(s,-sp.Rational(5,4))
    assert static.rank() == 10 and tensor.subs(point).rank() == 6
    assert static*sp.kronecker_product(p,p)*tensor.subs(point) == sp.zeros(10,16)
    # In degree one changing s is the left twist (1+4J)^(s+5/4).
    alpha = s + sp.Rational(5,4)
    delta = sum((sp.expand_func(sp.binomial(alpha,k))*(4*jordan)**k for k in range(4)),sp.zeros(4))
    assert (multi-static*sp.kronecker_product(delta,sp.eye(4))).applyfunc(sp.expand) == sp.zeros(10,16)
    # BILN Table 8, in its original multiplication order and signs.
    word = {pair:sp.eye(16)[:,i] for i,pair in enumerate(PAIRS)}
    def com(i,j):
        return word[i,j]-word[j,i]
    coeffs = [
        (0,1,{(0,0):-4*s}),
        (1,2,{(1,1):-4*(s+1),(0,1):8*(s+1)*(s+2),(0,2):4*(s+2)}),
        (0,2,{(0,1):-4*s,(0,0):8*s-8*s**2}),
        (1,3,{(1,2):-4*(s+1),(1,1):-8*s*(s+1),(0,3):4*(s+3),
              (0,1):sp.Rational(64,3)*s*(s+1)*(s+2),(0,2):16*(s+1)*(s+2)}),
        (0,3,{(0,2):-4*s,(0,1):8*(s-s**2),(0,0):sp.Rational(64,6)*(-s**3+3*s**2-2*s)}),
        (2,3,{(2,2):-4*(s+2),(1,2):8*(s+2)*(s+3),(1,3):4*(s+3),
              (0,2):-sp.Rational(64,6)*(s+2)*(s+3)*(s+4),(0,3):-8*(s+3)*(s+4)}),
    ]
    for i,j,rhs in coeffs:
        rel = com(i,j) - sum((coefficient*word[pair] for pair,coefficient in rhs.items()),sp.zeros(16,1))
        assert (multi*rel).applyfunc(sp.expand) == sp.zeros(10,1), (i,j)


def centralizer_fields(tensor):
    jordan = sp.Matrix(4, 4, lambda i, j: int(i+1 == j))
    coords = (l,a,u,b,c)
    fields = [(4*b,2*d+e+2*f,-e,2*h,8*g+2*h),(-3*e/2,0,12*g+6*h,0,0)]
    for power, field in zip((2,3), fields):
        v = jordan**power
        deriv = sp.kronecker_product(v,sp.eye(4)) + sp.kronecker_product(sp.eye(4),v)
        actual = deriv*tensor + tensor*deriv.T
        expected = sum((slope*tensor.diff(var) for slope,var in zip(field,coords)),sp.zeros(16))
        assert (actual-expected).applyfunc(sp.expand) == sp.zeros(16)


def test_branch_two(tensor, alt):
    point = {l:-sp.Rational(625,18)+25, a:sp.Rational(125,12)-15, u:7,
             b:sp.Rational(50,3), c:3, d:-sp.Rational(35,2), e:0,
             f:-sp.Rational(5,2), g:1, h:0}
    top = tensor.subs(point)
    jordan = sp.Matrix(4,4,lambda i,j: int(i+1 == j))
    twist = (-jordan/4).exp()
    for endomorphism in (sp.eye(4), twist):
        relations = sp.kronecker_product(sp.eye(4), endomorphism) * top * alt
        data = build_tangent_data(relations)
        matrices = [DomainMatrix.from_Matrix(data[key]).convert_to(sp.QQ) for key in ("mu","theta","orbit")]
        assert [matrix.rank() for matrix in matrices] == [44,45,14]
        assert (matrices[1] * matrices[2]).is_zero_matrix


if __name__ == "__main__":
    source = cyclic_source()
    exterior = check_schur(source)
    literature_identification(source)
    centralizer_fields(source)
    test_branch_two(source, exterior)
    print("PASS four rational CY regular-Jordan charts; branch II twist: ranks 44,45,14.")
