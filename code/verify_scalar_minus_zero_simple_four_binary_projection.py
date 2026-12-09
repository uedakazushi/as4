"""Project two torus-weight components to the spectral plane and test the sole closed point."""
from collections import defaultdict
from itertools import combinations_with_replacement, permutations
from pathlib import Path
import subprocess

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat
from verify_scalar_minus_zero_simple_centered_complete import VARIABLES, weight
from verify_scalar_minus_zero_simple_no_binary import encode, singular_command
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS, EDGES, OPEN, SPECTRUM, U, W, Z, arrow_supports, native_blocks, spectral_terms, spectrum,
)

RING = fmpq_mpoly_ctx.get(['z', 'w'])
z, w = RING.gens()
OPEN_POLY = fmpq_mpoly(encode(sp.prod(OPEN)), RING)


def component(mask, target, bound):
    _, gram, mixed, curve = native_blocks(SPECTRUM)
    missing = {u: 0 for i, u in enumerate(U) if not mask >> i & 1}
    indices = [i for i, v in enumerate(VARIABLES) if v not in missing]
    target = tuple(sorted(VARIABLES.index(sp.Symbol(v)) for v in target))
    columns = {target: 0}
    multipliers = defaultdict(list)
    for degree in range(bound % 2, bound-1, 2):
        for monomial in combinations_with_replacement(indices, degree):
            multipliers[weight(monomial)].append(monomial)

    rows = []
    for equation in gram.xreplace(missing)*mixed.inv().T*curve.xreplace(missing)-mixed:
        numerator, denominator = sp.cancel(equation).as_numer_denom()
        assert all(sp.rem(sp.prod(OPEN), f, Z, W) == 0 for f, _ in sp.factor_list(denominator)[1])
        terms = {}
        for powers, coefficient in sp.Poly(numerator, *VARIABLES).terms():
            if coefficient:
                word = tuple(j for j, n in enumerate(powers) for _ in range(n))
                terms[word] = coefficient
        if terms:
            source, = {weight(word) for word in terms}
            needed = tuple(a-b for a, b in zip(weight(target), source))
            for m in multipliers[needed]:
                rows.append({columns.setdefault(tuple(sorted(m+word)), len(columns)): c
                             for word, c in terms.items()})
    return rows, len(columns)


def singular(source):
    program, env = singular_command()
    root = Path(program).resolve().parent.parent
    lib = root/'share/singular/LIB'
    if lib.is_dir():
        env.setdefault('SINGULARPATH', str(lib))
    result = subprocess.run([program, '--no-shell', '--no-rc', '-q'], input=source+'quit;',
                            text=True, capture_output=True, env=env, check=True)
    assert '?' not in result.stdout and 'RESULT\n' in result.stdout, result.stdout[-1000:]
    return result.stdout.split('RESULT\n')[1].strip()


def spectral_annihilator(rows, ncols):
    vectors = ','.join('['+','.join(encode(row.get(i, 0)) for i in range(ncols))+']' for row in rows)
    src = ('LIB "elim.lib";ring R=0,(z,w),dp;option(redSB);short=0;module M='+vectors+
           ';module A=gen(1);ideal J=matrix(modulo(A,M));ideal G=sat(J,ideal('+str(OPEN_POLY)+
           '))[1];print("RESULT");print(std(G));')
    return fmpq_mpoly(singular(src), RING)


def projection(mask):
    rows, ncols = component(mask, ('t20', 't31'), 4)
    assert (len(rows), ncols) == {15: (84, 59), 30: (87, 66)}[mask]
    return spectral_annihilator(rows, ncols)


def orbit(poly):
    roots = (RING.constant(0), RING.constant(1), z, w)
    edges = {e for i, e in enumerate(EDGES) if 30 >> i & 1}
    result = []
    for p in permutations(range(4)):
        if {tuple(sorted((p[a], p[b]))) for a, b in edges} != edges:
            continue
        d, a, b = (roots[p[k]]-roots[p[0]] for k in (1, 2, 3))
        g = sum((c*a**i*b**j*d**(poly.total_degree()-i-j) for (i, j), c in poly.terms()), RING.constant(0))
        while not (h := g.gcd(OPEN_POLY)).is_constant():
            g = g/h
        g = g/g.leading_coefficient()
        if g not in result:
            result.append(g)
    return result


def mod41(value):
    return int(value.numerator)*pow(int(value.denominator), -1, 41) % 41


def check():
    _, units, group, eqs = spectrum(False)
    terms = spectral_terms(eqs, units)
    for mask, indices in ((15, (72, 77, 78, 79)), (30, (43, 46, 47))):
        supports = arrow_supports(mask, terms, group)
        required = {(2, 0), (3, 1)} if mask == 15 else {
            (i, j) for i, j in ARROWS if (i < 2) != (j < 2)}
        assert all(required <= set(supports[i]) for i in indices)
    assert projection(15) == 1
    f = projection(30)
    assert f.total_degree() == 18
    f, g = orbit(f)
    source = ('LIB "elim.lib";ring R=0,(z,w),dp;ideal I='+str(f)+','+str(g)+
              ';ideal G=std(sat(I,ideal('+str(OPEN_POLY)+'))[1]);print("RESULT");print(dim(G));print(vdim(G));')
    assert singular(source).splitlines() == ['0', '112']
    factors = f.resultant(g, 1).factor()[1]
    assert sorted((p.total_degree(), n) for p, n in factors) == [(1, 21), (1, 21), (1, 85), (1, 85), (112, 1)]
    assert all(int(c.denominator) % 41 for h in (f, g) for _, c in h.terms())
    assert {str(p) for p, _ in factors if p.total_degree() == 1} == {'z', 'z - 1', 'z + 1', 'z - 2'}
    point = (3, 25)
    for p, _ in factors:
        if p.total_degree() == 1:
            assert mod41(p(*point)) != 0
    assert mod41(OPEN_POLY(*point)) and all(mod41(h(*point)) == 0 for h in (f, g))
    jacobian = f.derivative(0)*g.derivative(1)-f.derivative(1)*g.derivative(0)
    assert mod41(jacobian(*point)) == 33

    rows, ncols = component(30, ('u02', 'u02', 'u12', 't30', 't30'), 5)
    assert (len(rows), ncols) == (142, 110)
    matrix = nmod_mat(len(rows), ncols, 41)
    for i, row in enumerate(rows):
        for j, c in row.items():
            matrix[i, j] = int(c.subs({Z: 3, W: 25})) % 41
    assert matrix.rank() == ncols
    print('PASS: noncentral four-edge supports exhausted by the weight projections and the degree-112 orbit.')


if __name__ == '__main__':
    check()
