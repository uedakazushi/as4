"""Curvature, PBW ambiguities and dual quadrics for the two reducible Klein charts."""
from itertools import combinations, product

import sympy as sp


pairs = list(combinations(range(4),2))
a,b,c,d = range(4)


def curvature(eta, gram):
    def inner(x,y):
        return (x.T*gram*y)[0]
    return sp.Matrix(6,6,lambda i,j:
        inner(eta[pairs[i][0]][pairs[j][0]],eta[pairs[i][1]][pairs[j][1]])
        -inner(eta[pairs[i][0]][pairs[j][1]],eta[pairs[i][1]][pairs[j][0]]))


def curvature_checks():
    p,q,r = sp.eye(3).columnspace()
    o = sp.zeros(3,1)
    A,B,C,D,E,F,G = sp.symbols("A B C D E F G")
    h = sp.Matrix([[A,B,C],[B,C,D],[C,D,E]])
    s,t = h.inv()[:,2],h.inv()[:,0]
    mat = [[p,q,o,o],[q,r,o,o],[o,o,s,o],[o,o,o,t]]
    cur = curvature(mat,h).applyfunc(sp.cancel)
    assert cur[:,[0,1,4]].is_zero_matrix
    assert cur.extract([2,3,5],[2,3,5]) == sp.diag(1,1,sp.cancel((s.T*h*t)[0]))
    assert sp.cancel(h.det()*(s.T*h*t)[0]) == B*D-C**2
    h = sp.Matrix([[A,B,C],[B,D,0],[C,0,E]])
    p,q,s = sp.eye(3).columnspace()
    r = h.inv()*sp.Matrix([D,F,0])
    t = h.inv()*sp.Matrix([E,0,G])
    mat = [[p,q,s,o],[q,r,o,o],[s,o,t,o],[o,o,o,s]]
    cur = curvature(mat,h).applyfunc(sp.cancel)
    assert cur[:,[0,1,4]].is_zero_matrix
    k = sp.cancel((r.T*h*t)[0])
    assert cur.extract([2,3,5],[2,3,5]) == sp.Matrix([[C,0,E],[0,k,0],[E,0,G]])
    assert k.subs({A:1,B:0,C:0,D:1,E:1,F:1,G:1}) != 0


def normal_form(word, rules, strategy):
    positions = [i for i in range(len(word)-1) if word[i:i+2] in rules]
    if not positions:
        return {word:sp.Integer(1)}
    i = positions[strategy]
    result = {}
    for sub,coefficient in rules[word[i:i+2]].items():
        for w,f in normal_form(word[:i]+sub+word[i+2:],rules,strategy).items():
            result[w] = result.get(w,0)+coefficient*f
    return {w:sp.expand(x) for w,x in result.items() if sp.expand(x)!=0}


def pbw_checks():
    f,g,h,i = sp.symbols("f g h i")
    for mixed in (False,True):
        rules = {(a,a):{():f}, (b,b):{():g}, (c,c):{():h}, (d,d):{():i},
                 (b,a):{(a,b):-1,():sp.Symbol("u")},(b,c):{(c,b):1},
                 (d,a):{(a,d):1},(d,c):{(c,d):1}}
        if mixed:
            rules[d,d].update({(a,c):-1,(c,a):-1})
        checks = [w for w in product(range(4),repeat=3) if w[:2] in rules and w[1:] in rules]
        assert len(checks)==12
        for word in checks:
            assert normal_form(word,rules,0)==normal_form(word,rules,-1)
    print("PASS all 24 central-coefficient PBW ambiguities")


if __name__ == "__main__":
    curvature_checks()
    pbw_checks()
    print("PASS the two three-commutator reducible Klein curvature normal forms")
