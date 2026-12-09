"""Exact overlap identities for common-factor and two-square projected pencils."""
import sympy as sp

from verify_scalar_minus_ternary_one_square_projection import add, bracket, multiply, scale
from verify_scalar_minus_ternary_product_line import reduce_word


def normal(poly, rules):
    return add(*(scale(value, reduce_word(word, rules)) for word, value in poly.items()))


def overlap(left, right, rules):
    first = multiply(rules[left], {right[-1]: 1})
    second = multiply({left[0]: 1}, rules[right])
    return normal(add(first, scale(-1, second)), rules)


def common_factor():
    t, d, A, B, e = sp.symbols('t d A B e')
    rules = {'yy': {'xy': t, 'xx': d}, 'yz': {'yx': A, 'zx': B, 'xx': e}}
    assert overlap('yy','yy',rules) == {
        'xxy': t**2+d, 'xxx': t*d, 'yxy': -t, 'yxx': -d}
    row = overlap('yy','yz',rules)
    expected = {'xxz': d, 'xzx': t*B, 'zxx': -B**2, 'yxx': -A*B-e,
                'xxx': t*e-A*d-B*e}
    assert all(sp.expand(row.get(word, 0)-expected.get(word, 0)) == 0
               for word in row.keys() | expected.keys())
    assert sp.expand(row['xxx'].subs({d: B**2-t*B, e: -A*B})) == 0


def two_squares():
    b,e,d,f,a,J,B,C = sp.symbols('b e d f a J B C')
    x,y,z = ({w: 1} for w in 'xyz')
    rules = {'yy': {'xz': b,'zx': -b,'xx': d}, 'zz': {'xy': e,'yx': -e,'xx': f}}
    left = overlap('yy','yy',rules)
    right = overlap('zz','zz',rules)
    D = bracket(y,z)
    target = normal(bracket(D,x), rules)
    # The terms with fewer W letters are commutators of x² with W.
    residual = add(target, scale(-1/b,left), scale(1/e,right),
                   scale(d/b,bracket({'xx': 1},y)), scale(-f/e,bracket({'xx': 1},z)))
    assert all(sp.cancel(v) == 0 for v in residual.values())

    dx = scale(a,D)
    dy = add(scale(B,bracket(z,x)), scale(J,bracket(x,y)))
    dz = add(scale(J,bracket(z,x)), scale(C,bracket(x,y)))
    def anti(u,v):
        return add(multiply(u,v), multiply(v,u))
    residuals = [
        add(bracket(dy,y), scale(-b,anti(dx,z)), scale(b,anti(dz,x)),
            scale(-(J+b*a*e), bracket(bracket(x,y),y)), scale(-d,bracket(dx,x))),
        add(bracket(dz,z), scale(-e,anti(dx,y)), scale(e,anti(dy,x)),
            scale(-(-J-a*b*e), bracket(bracket(x,z),z)), scale(-f,bracket(dx,x))),
    ]
    # In degree three these relations generate exactly the subspace used in the proof.
    rels = [add({word: 1},scale(-1,rhs)) for word,rhs in rules.items()]
    generators = [multiply(seq,rel) for rel in rels for seq in (x,y,z)]
    generators += [multiply(rel,seq) for rel in rels for seq in (x,y,z)]
    generators += [bracket({'xx': 1},v) for v in (y,z)]
    words = sorted(set().union(*generators,*residuals))
    matrix = sp.Matrix([[r.get(w,0) for w in words] for r in generators])
    nullspace = matrix.nullspace()
    for residual in residuals:
        vector = sp.Matrix([[residual.get(w,0) for w in words]])
        assert all(sp.cancel((vector*k)[0]) == 0 for k in nullspace)


if __name__ == '__main__':
    common_factor()
    two_squares()
    print('PASS common-factor overlaps and both symbolic two-square differential identities')
