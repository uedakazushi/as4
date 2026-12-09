"""Exact support sieve for four binary edges on four distinct eigenlines."""
from itertools import combinations
import subprocess

import sympy as sp
from verify_scalar_minus_zero_simple_no_binary import encode, singular_command
from verify_scalar_minus_zero_simple_one_binary import (
    EDGES, Q, W, Z, arrow_supports, normalized_system, run_singular,
    spectral_terms, spectrum,
)

COUNTS = {True: {15: 145, 30: 48, 39: 119, 45: 86}, False: {15: 80, 30: 48}}
CENTER_SLIM = {
    15: {123, 137, 138, 140}, 30: {46, 47}, 39: {104, 117},
    45: {40, 75, 78, 80, 83, 84, 85},
}
PAIRED = ((0, 1), (1, 0), (2, 3), (3, 2))
SIX = ((0, 1), (0, 2), (1, 0), (1, 2), (2, 3), (3, 2))


def slim_check(variables, equations, targets=(1,)):
    reductions = [f'if(reduce({encode(f)},G)!=0){{print("FAIL");}}' for f in targets]
    source = ('ring R=0,(' + ','.join(map(str, variables)) + '),dp;\n'
              'ideal I=' + ','.join(map(encode, equations)) + ';\n'
              'ideal G=slimgb(I);\n' + '\n'.join(reductions) + '\nprint("CHECKED");quit;')
    exe, env = singular_command()
    out = subprocess.run([exe, '--no-shell', '--no-rc', '-q'], env=env,
                         input=source, text=True, capture_output=True, check=True)
    lines = out.stdout.splitlines()
    assert '?' not in out.stdout and 'FAIL' not in lines and 'CHECKED' in lines, out.stdout[-600:]


def slim_unit(variables, equations):
    slim_check(variables, equations)


NONCENTRAL_PENDING = {15: {62, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79},
                      30: {43, 45, 46, 47}}
NONCENTRAL_SPLIT = {15: {40, 55, 56, 57, 58, 59, 60, 61, 64, 66, 68, 69},
                    30: {36, 37, 41, 42, 44}}


def verify(central):
    _, units, group, equations = spectrum(central)
    terms = spectral_terms(equations, units)
    masks = {min(sum(1 << EDGES.index(tuple(sorted((p[i], p[j])))) for i, j in edges)
                 for p in group) for edges in combinations(EDGES, 4)}
    assert masks == set(COUNTS[central])
    for mask, count in COUNTS[central].items():
        graphs = arrow_supports(mask, terms, group)
        assert len(graphs) == count
        for index, graph in enumerate(graphs):
            if central and (mask, index) == (45, 6):
                assert graph == ((0, 2), (1, 3), (2, 0), (3, 1))
                continue
            if not central:
                if index in NONCENTRAL_PENDING[mask]:
                    assert len(graph) >= 9
                    continue
                if mask == 30 and index in (4, 14, 28):
                    extra = ((0, 2), (0, 3), (1, 2), (1, 3))
                    expected = {4: PAIRED, 14: SIX, 28: tuple(sorted(PAIRED + extra))}
                    assert graph == expected[index]
                    continue
            free, polys = normalized_system(equations, units, mask, graph,
                                             not central and len(graph) >= 8)
            if polys == [1]:
                continue
            variables = free + list(Q) + ([Z] if central else [Z, W])
            factors = free + sorted(units, key=str)
            if (central and (mask, index) == (15, 144)) or (not central and index in NONCENTRAL_SPLIT[mask]):
                inverse = list(sp.symbols(f'a0:{len(factors)}'))
                opened = polys + [v*f-1 for v, f in zip(inverse, factors)]
                if not central and (mask, index) == (30, 41):
                    slim_unit(variables + inverse, opened)
                else:
                    run_singular(variables + inverse, opened, [1])
                continue
            iv = sp.Symbol('iv')
            equations_open = polys + [iv*sp.prod(factors)-1]
            if (central and index in CENTER_SLIM[mask]) or (not central and mask == 30 and index in (13, 23, 29, 31, 32)):
                slim_unit(variables + [iv], equations_open)
            else:
                run_singular(variables + [iv], equations_open, [1])
        print(f'CHECKED central={central}, mask={mask}', flush=True)


if __name__ == '__main__':
    verify(True)
    verify(False)
    print('PASS: centered four-edge support sieve and all but the listed dense noncentral charts')
