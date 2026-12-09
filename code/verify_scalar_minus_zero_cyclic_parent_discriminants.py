"""Mixed Vandermonde minors and local parent-pair Gram identities at four simple eigenpoints."""
from itertools import combinations,permutations,product

import sympy as sp

from verify_scalar_minus_four_commutators import mixed_tensor


def check():
    roots=sp.symbols("t:4")
    odd=mixed_tensor(sp.diag(*roots))
    edges=list(combinations(range(4),2))
    def entry(f,p,q,eps,eta):
        return sp.expand(f[p+q]+eps*f[p[::-1]+q]+eta*f[p+q[::-1]]+eps*eta*f[p[::-1]+q[::-1]])
    L=sp.Matrix([[entry(odd,p,q,1,-1) for q in edges] for p in edges])
    cyclic={}
    for w in product(range(4),repeat=4):
        representative=min(w[j:]+w[:j] for j in range(4))
        cyclic[w]=0 if any(w[j]==w[(j+1)%4] for j in range(4)) else sp.Symbol("u"+"".join(map(str,representative)))
    for i in range(4):
        star=[j for j,p in enumerate(edges) if i in p]
        triangle=[j for j in range(6) if j not in star]
        D=sp.prod(roots[a]-roots[b] for j in triangle for a,b in [edges[j]])
        assert sp.expand(L.extract(triangle,star).det()**2-4**6*D**2)==0
        assert L.extract(star,star)==sp.zeros(3)
        oriented=[(i,j) for j in range(4) if j!=i]
        s=sp.Matrix([[entry(cyclic,p,q,1,1) for q in oriented] for p in oriented])
        a=sp.Matrix([[entry(cyclic,p,q,-1,-1) for q in oriented] for p in oriented])
        assert s==a
    # The three moment identities are those used to bound the number of full local forms.
    for n in (0,1,2):
        assert sp.cancel(sum(x**n/sp.prod(x-y for y in roots if y!=x) for x in roots))==0


if __name__=="__main__":
    check()
    print("PASS all mixed Vandermonde cofactors and equal local symmetric/alternating Gram forms at the four eigendirections")
