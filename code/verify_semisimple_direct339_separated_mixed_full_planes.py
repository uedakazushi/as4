"""Cyclic inverse conditions and finite ranks for the three full separated pencils."""

from itertools import product

from flint import nmod_mat
import sympy as sp


P = 65537


def data(a, c, d, auxiliary):
    f = sp.Matrix([[0,a,-a,1],[a,c,-1,d],[-a,-1,-c,-d],[1,d,-d,0]])
    g = -sp.kronecker_product(auxiliary, sp.eye(2))[:,[0,2,1,3]]
    return f, g


def cyclic_defects(mat):
    return {sp.factor(mat[2*i+j,2*k+ell]-mat[2*ell+i,2*j+k])
            for i,j,k,ell in product(range(2), repeat=4)}


def check_conditions():
    a,c,d,k = sp.symbols("a c d k")
    f,g = data(a,c,d,sp.diag(1,k))
    assert sp.expand(f.det()+(4*a*d-1-c**2)) == 0
    common = 4*a*d-2-c**2
    lin = k+1+(1-k)*c
    base = [k*common, a*k*lin,d*lin,2*a*d*(k**2-1)-c*(k**2+1)]
    expected = {sp.factor(s*v) for v in base for s in (1,-1)} | {0}
    # Duplicate signed equations may appear with either orientation only.
    result = cyclic_defects(g.T*f.adjugate()*g)
    assert result <= expected and all(sp.factor(v) in result or sp.factor(-v) in result for v in base)
    f,g = data(a,c,d,sp.Matrix([[1,1],[0,1]]))
    base = [common, 2*d*(1+d),2*(1+d)*(c-d),2*a-2*a*d-c-d+c**2-c*d]
    result = cyclic_defects(g.T*f.adjugate()*g)
    expected = {sp.factor(s*v) for v in base for s in (1,-1)} | {0}
    assert result <= expected and all(sp.factor(v) in result or sp.factor(-v) in result for v in base)


def check_dual_dimensions(k,c,a,d):
    f,g = data(a,c,d,sp.diag(1,k))
    generators = sp.zeros(16,6)
    pure_u, pure_v = (0,1,4,5),(10,11,14,15)
    for col in range(4):
        for j in range(4):
            generators[pure_u[j],col] = f[j,col]
            generators[pure_v[j],col] = g[col,j]
    generators[2,4] = generators[7,4] = generators[8,5] = 1
    generators[13,5] = k
    raw = nmod_mat(6,16,[int(x)%P for x in generators.T],P)
    dual, nullity = raw.nullspace()
    assert nullity == 10
    rules = [[(j//4,j%4,int(dual[j,col])) for j in range(16) if dual[j,col]]
             for col in range(10)]
    for degree, expected in ((3,4),(4,1)):
        dim = 4**degree
        mat = nmod_mat(dim,(degree-1)*4**(degree-2)*10,P)
        col = 0
        for i in range(degree-1):
            for prefix in range(4**i):
                for suffix in range(4**(degree-2-i)):
                    for rule in rules:
                        for l,r,coef in rule:
                            row = (16*prefix+4*l+r)*4**(degree-2-i)+suffix
                            mat[row,col] = coef
                        col += 1
        assert dim-mat.rank() == expected


def main():
    check_conditions()
    check_dual_dimensions(-1,0,1,(P+1)//2)
    for k,c in product(sp.sqrt_mod(-1,P,all_roots=True),sp.sqrt_mod(-2,P,all_roots=True)):
        check_dual_dimensions(k,c,0,0)
    print("PASS separated full mixed planes: all inverse-cyclic supports and dual dimensions for the three regular orbits")


if __name__ == "__main__":
    main()
