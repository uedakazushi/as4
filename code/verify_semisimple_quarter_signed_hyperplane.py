"""Native middle blocks and the two binary similitude charts for a signed quarter-root hyperplane."""
from itertools import product

import sympy as sp

from verify_semisimple_direct321_bounded_spectra import quadratic_characters, koszul_positive


def check(u):
    symbols = sp.symbols("q:9")
    Q = sp.Matrix(3,3,symbols)
    k = sp.symbols("k:6")
    K = sp.Matrix([[k[0],k[1],k[2]],[k[1],k[3],k[4]],[k[2],k[4],k[5]]])
    W = {}
    def install(word, value):
        for _ in range(4):
            assert word not in W or W[word]==value
            W[word] = value
            value = sp.expand((-u if word[-1]!=3 else u)*value)
            word = word[-1:]+word[:-1]
    for i,j in product(range(3),repeat=2):
        install((i,j,3,3),Q[i,j])
        install((i,3,j,3),K[i,j])
    pairs = [(i,3) for i in range(3)]+[(3,i) for i in range(3)]
    mixed = sp.Matrix([[W[p+q] for q in pairs] for p in pairs])
    assert mixed==K.row_join(u*Q.T).col_join((u*Q).row_join(u*K))
    assert all(W[3,3,i,j]==-Q[i,j] for i,j in product(range(3),repeat=2))
    a = sp.Symbol("a", nonzero=True)
    metric = sp.Matrix([[0,1],[1,0]])
    for h in (sp.diag(a,1/(a*u)),sp.Matrix([[0,a],[1/(a*u),0]])):
        q = -metric*h.T
        G = (-h).col_join(sp.eye(2))
        expected = metric.row_join(u*q.T).col_join((u*q).row_join(u*metric))
        assert G*(u*metric)*G.T==expected

if __name__=="__main__":
    for v in ((1,3),(3,1)):
        assert [r for r in quadratic_characters((3,1),4,v) if koszul_positive((3,1),4,v,r)]==[((0,2),(2,4))]
    check(sp.I)
    check(-sp.I)
    print("PASS both signs, intrinsic mixed rank-two plane graphs and both normalized binary pencil types")
