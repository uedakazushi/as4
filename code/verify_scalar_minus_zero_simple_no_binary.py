"""Check all 28 normalized noncentral arrow supports and the equilateral solutions."""
from itertools import combinations, permutations, product
import subprocess

import sympy as sp
from flint import fmpq, fmpq_mat

from verify_scalar_minus_zero_simple_spectral_certificates import EDGES, OPPOSITE, native_blocks
from verify_scalar_quarter_onepoint_ci_complete import singular_command


VERTICES = tuple(range(4))
ARROWS = tuple(permutations(VERTICES, 2))
Z, W = sp.symbols('z w')
Q = sp.symbols('q0:3')
OPEN = (Z, W, Z-1, W-1, W-Z, W+Z-1, W-Z-1, W-Z+1)
DISCRIMINANT = sp.prod(OPEN)
SPECTRUM = (0, 1, Z, W)


def arrow(e):
    return sp.Symbol('t%d%d' % e)


def supports():
    found = set()
    for count in range(2, 12):
        for arcs in combinations(ARROWS, count):
            if min(len({e[j] for e in arcs}) for j in range(2)) < 2:
                continue
            a = set(arcs)
            if any(len({i, j, k, l}) == 4 and not {(i, l), (k, j)} <= a
                   for (i, j), (k, l) in combinations(arcs, 2)):
                continue
            found.add(min(tuple(sorted((p[i], p[j]) for i, j in a)) for p in permutations(VERTICES)))
    return sorted(found, key=lambda g: (len(g), g))


def forest(arcs):
    labels = list(VERTICES)
    result = set()
    for i, j in arcs:
        if labels[i] != labels[j]:
            old, new = labels[i], labels[j]
            labels = [new if value == old else value for value in labels]
            result.add((i, j))
    return result


def encode(poly):
    return str(poly).replace('**', '^')


def run_singular(variables, equations, checks):
    source = ['ring R=0,(' + ','.join(map(str, variables)) + '),dp;',
              'ideal I=' + ','.join(encode(f) for f in equations) + ';',
              'ideal G=std(I);']
    source += [f'if(reduce({encode(f)},G)!=0){{print("FAIL");}}' for f in checks]
    source += ['print("CHECKED");', 'quit;']
    program, env = singular_command()
    result = subprocess.run([program, '--no-shell', '--no-rc', '-q'], env=env, input='\n'.join(source),
                            text=True, capture_output=True, check=True)
    assert 'CHECKED' in result.stdout and 'FAIL' not in result.stdout and '?' not in result.stdout


def dense_reduction(equations, rest):
    # All variables in rest are nonzero. Scalar multiples of the eight specified
    # spectral factors can also be removed pointwise on the input open set.
    allowed = set(rest) | {sp.factor_list(f)[1][0][0] for f in OPEN}

    def is_unit(f):
        return all(p in allowed for p, n in sp.factor_list(f)[1])

    def clean(polys):
        cleaned = []
        for f in polys:
            n = sp.cancel(f).as_numer_denom()[0]
            if n != 0:
                cleaned.append(sp.prod(p**a for p, a in sp.factor_list(n)[1] if p not in allowed))
        return list(dict.fromkeys(cleaned))

    equations = clean(equations)
    for symbol in ('t21', 'q1', 't31', 't12', 't13', 't32', 'q0', 'q2'):
        v = sp.Symbol(symbol)
        options = []
        for f in equations:
            c = f.diff(v)
            if c != 0 and not c.has(v) and is_unit(c):
                g = sp.factor(-(f-c*v)/c)
                options.append((sp.count_ops(g), g))
        assert options, v
        value = min(options, key=lambda obj: obj[0])[1]
        equations = clean([f.subs(v, value) for f in equations])
    base = [f for f in equations if f.free_symbols <= {Z, W}]
    assert sp.groebner(base, Z, W).reduce(Z)[1] == 0


def check_supports():
    names, gram, mixed, curvature = native_blocks(SPECTRUM)
    residual = gram * mixed.inv().T * curvature - mixed
    binary_zero = {sp.Symbol(n): 0 for n in names if n.startswith('u')}
    all_graphs = supports()
    assert len(all_graphs) == 28
    for i, graph in enumerate(all_graphs):
        tree = forest(graph)
        fixed = dict(binary_zero)
        fixed.update({arrow(e): int(e in tree) for e in ARROWS if e in tree or e not in graph})
        remaining = [arrow(e) for e in graph if e not in tree]
        equations = [sp.cancel(f.xreplace(fixed)).as_numer_denom()[0] for f in residual]
        equations = list(dict.fromkeys(f for f in equations if f != 0))
        if i == 27:
            dense_reduction(equations, remaining)
            continue
        aux = sp.Symbol('iv')
        equations.append(aux * DISCRIMINANT * sp.prod(remaining) - 1)
        targets = [1]
        if i == 23:
            assert set(graph) == set(permutations(range(3), 2))
            t = lambda i, j: arrow((i, j))
            targets = [Z - 3*W + 1, 3*W**2 - 3*W + 1, Q[2]**2 - W**2,
                       Q[1] - (3*W-2)*Q[2], Q[0] - (1-3*W)*Q[2],
                       3*t(1, 0)+4, t(1, 2)+2*Q[2], 3*t(2, 0)+12*W-8, t(2, 1)+2*Q[2]]
        run_singular(remaining + list(Q) + [Z, W, aux], equations, targets)


def field(f):
    return sp.rem(sp.sympify(f).expand(), W**2-W+sp.Rational(1, 3), W)


def inverse(f):
    return sp.invert(field(f), W**2-W+sp.Rational(1, 3), W)


def exceptional(sign):
    roots = (0, 1, 3*W-1, W)
    names, gram, mixed, curvature = native_blocks(roots)
    h = sign*W
    data = dict(t01=1, t02=1, t10=-sp.Rational(4, 3), t12=-2*h,
                t20=sp.Rational(8, 3)-4*W, t21=-2*h,
                q2=h, q1=(3*W-2)*h, q0=(1-3*W)*h)
    sub = {sp.Symbol(key): field(data.get(key, 0)) for key in names}
    gram, curvature = gram.xreplace(sub), curvature.xreplace(sub)
    mi = mixed.inv().applyfunc(lambda f: field(f.as_numer_denom()[0])*inverse(f.as_numer_denom()[1]))
    assert (gram*mi.T*curvature-mixed).applyfunc(field) == sp.zeros(6)

    def sym(a, b, c, d):
        if a == b or c == d:
            return 0
        return gram[EDGES.index(tuple(sorted((a,b)))), EDGES.index(tuple(sorted((c,d))))]

    def word(a, b, c, d):
        odd = sp.LeviCivita(a, b, c, d)*(roots[a]-roots[b]+roots[c]-roots[d])
        return field(sym(a,b,c,d)+sym(a,d,b,c)-sym(a,c,b,d)+odd)

    binary = tuple(product(range(3), repeat=2))
    left = sp.Matrix([[word(3,i,j,k) for j,k in binary] for i in range(3)])
    right = sp.Matrix([[word(3,j,k,i) for j,k in binary] for i in range(3)])
    assert any(field(left[:, cols].det()) for cols in combinations(range(9), 3))
    for i in range(3):
        j = (i-sign) % 3
        assert any(right.row(j))
        assert all(not field(left[i,a]*right[j,b] - left[i,b]*right[j,a])
                   for a,b in combinations(range(9), 2))
    rows = []
    for prefix in range(3):
        for pre in product(range(3), repeat=prefix):
            for post in product(range(3), repeat=2-prefix):
                for i in range(3):
                    row = [sp.S.Zero]*81
                    for j,(a,b) in enumerate(binary):
                        idx = sum(x*3**(3-h) for h,x in enumerate(pre+(a,b)+post))
                        row[idx] = left[i,j]
                    const = [fmpq(str(v.coeff(W,0))) for v in row]
                    linear = [fmpq(str(v.coeff(W,1))) for v in row]
                    rows.extend([const+linear, [-x/3 for x in linear]+[x+y for x,y in zip(const,linear)]])
    assert fmpq_mat(rows).rank() == 132
    for p3 in permutations(range(3)):
        p = p3 + (3,)
        orientation = sp.LeviCivita(*p)
        factor = roots[p[1]]-roots[p[0]]
        new_w = field((roots[3]-roots[p[0]])*inverse(factor))
        edge = EDGES.index(tuple(sorted((p[0], 3))))
        new_h = field(sub[Q[min(edge,OPPOSITE[edge])]]*inverse(orientation*factor))
        assert new_w == (W if orientation == 1 else 1-W)
        assert field(new_h - orientation*sign*new_w) == 0


if __name__ == '__main__':
    check_supports()
    for sign in (1, -1):
        exceptional(sign)
    print('PASS 28 graphs at all noncentral spectra and both equilateral isomorphism classes')
