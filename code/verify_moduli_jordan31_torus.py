"""Exact tangents of the two torus-bearing (3,1) families and their CY degenerations."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks


def ore_relations(b, d, e, c, a):
    b, d, e, c, a = map(sp.Rational, (b,d,e,c,a))
    h = b-2*e
    q = 2*e**2-2*b*e+(2*b**2-d)/3
    relations = sp.zeros(16,6)
    rules = [
        {"yx":1, "xy":-1, "xx":h},
        {"zx":1, "xz":-1, "xy":h, "xx":-q},
        {"zy":1, "yz":-1, "xz":b-4*e, "yy":e, "xy":e*h-q,
         "xx":c-(2*d-b**2)*h/3-2*e*q},
    ]
    for j, rule in enumerate(rules):
        for (x,y), value in rule.items():
            relations[4*"xyz".index(x)+"xyz".index(y), j] = value
    jordan = sp.Matrix([[0,1,0],[0,0,1],[0,0,0]])
    sigma = a*jordan.exp()*(sp.eye(3)+b*jordan+d*jordan**2).inv()
    for j in range(3):
        relations[12+j,3+j] = 1
        for i in range(3):
            relations[4*i+3,3+j] = -sigma[i,j]
    return DomainMatrix.from_Matrix(relations).convert_to(sp.QQ)


def cubic_limits():
    s,x,y,z = sp.symbols("s x y z")
    variables = (x,y,z)
    differential = (s*x, x, y-s*z)
    def derive(f):
        return sp.expand(sum(v*f.diff(u) for u,v in zip(variables,differential)))
    quadric = 2*x*z-y**2
    middle = x-s*y
    assert derive(quadric) == derive(middle) == 0
    assert middle.subs(s,0) == x
    extreme = x-2*s*y+2*s**2*z
    assert derive(x) == s*x and sp.expand(derive(extreme)+s*extreme) == 0
    assert sp.expand(x*extreme-middle**2-s**2*quadric) == 0
    assert (x*middle*extreme).subs(s,0) == x**3


if __name__ == "__main__":
    cubic_limits()
    assert theta_ranks(ore_relations(3,1,1,7,2)) == (44,42)
    assert theta_ranks(ore_relations(2,2,1,0,2)) == (44,43)
    print("PASS: both CY cubic limits and exact (3,1) Grassmann tangents 18,17.")
