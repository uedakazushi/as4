"""Exact pointed four-eigenvalue tests from the volume and six native symmetric products."""
from itertools import combinations, combinations_with_replacement, permutations
import subprocess

import sympy as sp
from verify_scalar_quarter_onepoint_ci_complete import singular_command


EDGES = tuple(combinations(range(4), 2))
OPPOSITE = tuple(EDGES.index(tuple(sorted(set(range(4)) - set(e)))) for e in EDGES)


def native_blocks(eigenvalues):
    gram = sp.zeros(6)
    names = []
    for i, j in combinations_with_replacement(range(6), 2):
        e, f = set(EDGES[i]), set(EDGES[j])
        if i == j:
            name = 'u' + ''.join(map(str, EDGES[i]))
        elif j == OPPOSITE[i]:
            name = 'q' + str(i)
        else:
            repeated, = e & f
            missing, = set(range(4)) - e - f
            name = f't{repeated}{missing}'
        names.append(name)
        gram[i, j] = gram[j, i] = sp.Symbol(name)

    def value(a, b, c, d):
        if a == b or c == d:
            return 0
        return gram[EDGES.index(tuple(sorted((a, b)))), EDGES.index(tuple(sorted((c, d))))]

    curvature = sp.Matrix([[value(a, d, b, c) - value(a, c, b, d)
                            for c, d in EDGES] for a, b in EDGES])
    mixed = sp.zeros(6)
    for i, (a, b) in enumerate(EDGES):
        c, d = EDGES[OPPOSITE[i]]
        mixed[i, OPPOSITE[i]] = sp.LeviCivita(a, b, c, d) * (eigenvalues[a] - eigenvalues[b])
    return names, gram, mixed, curvature


def pointed_equations(eigenvalues):
    names, gram, mixed, curvature = native_blocks(eigenvalues)
    inverse = mixed.inv()
    closure = gram * inverse.T * curvature * inverse - sp.eye(6)
    pointed = closure.xreplace({sp.Symbol('t01'): 1})
    polys = [sp.Poly(f).clear_denoms()[1].as_expr() for f in pointed if f]
    return [n for n in names if n != 't01'], polys


def check_spectrum(roots):
    executable, env = singular_command()
    code = []
    for a, b in permutations(roots, 2):
        c, d = sorted(set(roots) - {a, b})
        names, equations = pointed_equations((a, b, c, d))
        # Other repeated letters with the same missing letter are allowed.
        targets = [n for n in names if n.startswith('t') and n[-1] != '1']
        assert len(targets) == 9
        code += ['ring R=0,(' + ','.join(names) + '),dp;',
                 'ideal I=' + ','.join(str(p).replace('**', '^') for p in equations) + ';',
                 'ideal G=std(I);']
        code += [f'if(reduce({target},G)!=0){{print("FAIL");}}' for target in targets]
        code += ['print("POINTED-PASS");', 'kill R;']
    code.append('quit;')
    result = subprocess.run([executable, '--no-rc', '--no-shell', '-q'], input='\n'.join(code),
                            env=env, text=True, capture_output=True, check=True)
    assert '?' not in result.stdout and 'FAIL' not in result.stdout, result.stdout[-1200:]
    assert result.stdout.count('POINTED-PASS') == 12


if __name__ == '__main__':
    for roots in ((0, 1, 3, 7), (0, 1, 3, 8), (0, 1, 2, 5)):
        check_spectrum(roots)
    print('PASS all 36 ordered nonzero-word charts over QQ')
