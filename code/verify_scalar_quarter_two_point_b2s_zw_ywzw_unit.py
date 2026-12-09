"""On the marked B2s zw parent the single word ywzw is nonzero at every AS point."""
from itertools import combinations, product

import sympy as sp

from scalar_quarter_two_point_b2s_word_model import A, B, phases, word_model
from verify_scalar_quarter_two_point_b2s_zw_w_triple_empty import memberships


def check(b):
    Phi = word_model("zw")
    v = phases
    i = sp.I
    r,p = sp.symbols("r p")
    start = {v[1]:1,v[3]:0,B:b}
    def constraint(a,c):
        return sp.expand(sum(((1-r)*Phi["w"+k+a+c]-(1+r)*Phi[k+"w"+a+c]).xreplace(start)
                             for k in "yz"))
    assert sp.expand(constraint("y","z")-(r*v[9]-i*r+v[9]+i))==0
    assert sp.expand(constraint("z","y")-i*(r*v[9]-i*r-v[9]-i))==0
    partial = dict(start) | {r:0,v[9]:-i,v[0]:p+b*v[2]}
    for a,c,j in [("x","z",8),("x","y",6),("x","x",7)]:
        e = sp.expand(constraint(a,c).subs(partial,simultaneous=True))
        coeff = e.coeff(v[j])
        assert coeff and not coeff.free_symbols
        val = sp.expand(-e.subs(v[j],0)/coeff)
        partial = {k:sp.sympify(g).subs(v[j],val) for k,g in partial.items()} | {v[j]:val}
    F = {w:sp.expand(f.xreplace(partial)) for w,f in Phi.items()}
    assert all(sp.expand(F["wy"+w]+F["wz"+w]-F["yw"+w]-F["zw"+w])==0
               for w in map("".join,product("xyzw",repeat=2)))
    words = tuple("".join(a) for a in product("xyz",repeat=2))
    base = ["wz","wx","zw","xw"]
    anchor = sp.Matrix([[F[a+c] for c in base] for a in base])
    assert anchor.det()==-1
    cross = sp.Matrix([[F[a+c] for c in base] for a in words])
    H = sp.Matrix([[F[a+c] for c in words] for a in words])
    rem = (H+cross*anchor.inv()*cross.T).applyfunc(sp.expand)
    root = sp.Matrix([sp.expand(F["wy"+a]+F["wz"+a]) for a in words])
    assert root[4]==1-i
    equations = []
    for j,k in combinations([j for j in range(9) if j!=4],2):
        e = sp.expand(root[4]*rem[j,k]-root[j]*rem[4,k]+root[k]*rem[4,j])
        if e:
            equations.append(e)
    samples = [[s] for s in base]+[["wy","wz"],["yy"]]
    symmetric = [[s] if s==s[::-1] else [s,s[::-1]] for s in ["xx","xz","yy","yw","xw","zw"]]
    gate = sp.Matrix([[sum(F[u+w] for u in row for w in col)
                       for col in samples] for row in symmetric]).det(method="domain-ge")
    memberships([v[10],v[11],A,v[4],v[5],p,v[2]],equations,gate,[1])


if __name__=="__main__":
    for b in [0,1]:
        check(b)
    print("PASS the native zw projection equations force a nonzero ywzw in both parent charts")
