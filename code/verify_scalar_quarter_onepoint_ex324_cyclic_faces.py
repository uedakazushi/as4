"""Cyclic cubic phases when exactly one or none of c^3,d^3 occurs."""
from itertools import combinations, product
from sympy import I, Matrix, expand, eye, zeros


def check(eta):
    letters = range(3)
    pairs = list(product(letters,repeat=2))
    idx = {w:j for j,w in enumerate(pairs)}
    g = {(1,1,1):eta}
    for w,v in [((0,1,2),1),((0,2,1),-I)]:
        for j in letters:
            g[w[j:]+w[:j]] = v
    r = Matrix([[g.get((i,)+m,0) for m in pairs] for i in letters])
    p = r.rref()[1]
    inv = eye(9)[:,p]*r[:,p].inv()
    reps,forms,seen = [],[],set()
    for w in product(letters,repeat=4):
        orbit = [w[j:]+w[:j] for j in range(4)]
        if len(set(orbit))!=4 or w in seen:
            continue
        seen.update(orbit)
        z = zeros(9)
        for j,v in enumerate(orbit):
            z[idx[v[:2]],idx[v[2:]]] = I**j
        reps.append(w)
        forms.append(z)
    kernel = r.nullspace()
    m = Matrix([[expand(v.dot(z*w)) for z in forms] for v,w in combinations(kernel,2)])
    assert m.rank()==12 and len(forms)==18
    shifts = Matrix([[sum((-I)**j*g.get(w[j+1:]+w[:j],0) for j in range(4) if w[j]==x)
                      for x in letters] for w in reps])
    # The outer directions are in the order U,V,W of the proof.
    forms_u = {(0,0,0,2):-I,(0,0,1,1):1} if eta else {(0,0,0,2):1}
    forms_v = {(0,1,1,1):1}
    forms_w = {(1,2,2,2):1}
    outer = Matrix([[v.get(w,0) for v in (forms_u,forms_v,forms_w)] for w in reps])
    basis = shifts.row_join(outer)
    assert basis.rank()==6 and (m*basis).applyfunc(expand)==zeros(m.rows,6)
    corrections = [
        [{},{(0,0):-1 if eta else -I},{(1,0):I} if eta else {}],
        [{},{},{(1,1):1}],
        [{(2,2):1},{},{}],
    ]
    for j,v in enumerate(corrections):
        z = sum((c*q for c,q in zip(outer[:,j],forms)),zeros(9))
        assert (inv.T*z).applyfunc(expand)==Matrix([[a.get(w,0) for w in pairs] for a in v])


if __name__=='__main__':
    check(0)
    check(1)
    print('PASS. The secant conic and triangle each have three outer cyclic phases with the stated corrections.')
