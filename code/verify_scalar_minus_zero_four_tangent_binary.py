"""Two tangent binary kernels at transverse center axes, and the tangent-squarefree case."""
from functools import cache
from itertools import product
import sympy as S

from verify_scalar_minus_zero_four_central_binary import J, basis
def full_top(kind,r,l):
 if kind=='ts':
  C=S.Matrix([[0,0,1,0],[0,0,0,-1],[1,0,1,0],[0,-1,0,1]])
  H=S.Matrix([[0,0,-r,0],[0,0,0,r],[-r,0,-1/r,0],[0,r,0,-1/r]])
  U=[(0,0),(1,1),(1,1),(1,-1)]
  W=[(1,0),(0,0),(0,0),(0,1)]
  g=S.diag(1,-1)
 else:
  C=S.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,1]])
  H=S.Matrix([[0,0,0,r],[0,0,r,0],[0,r,0,0],[r,0,0,1/r]])
  U=[(0,0),(1,0),(1,0),(0,1)]
  W=[(0,0),(0,1),(0,1),(1,0)]
  g=S.Matrix([[0,1],[1,0]])
 K=H+l*J
 def top(w):
  if all(x<2 for x in w):return (S.Matrix(U[2*w[0]+w[1]]).T*g*S.Matrix(U[2*w[2]+w[3]]))[0]
  if all(x>=2 for x in w):return (S.Matrix(W[2*(w[0]-2)+w[1]-2]).T*g*S.Matrix(W[2*(w[2]-2)+w[3]-2]))[0]
  for z in range(4):
   i,j,k,h=w
   if i<2 and j<2 and k>=2 and h>=2:return C[2*i+k-2,2*j+h-2]
   if i<2 and j>=2 and k<2 and h>=2:return K[2*i+j-2,2*k+h-2]
   w=w[1:]+w[:1]
  return S.S.Zero
 return {w:top(w) for w in product(range(4),repeat=4)}


def native_schur(kind):
    r,s,p,q,l = S.symbols("r s p q l")
    if kind == "ts":
        C = S.Matrix([[0,0,1,0],[0,0,0,-1],[1,0,1,0],[0,-1,0,1]])
        X = S.kronecker_product(basis[0],r*basis[1]+s*basis[2])+S.kronecker_product(
            basis[1],p*basis[1]+q*basis[2])
        tail = 2*S.kronecker_product(basis[1],basis[0])
        rem = {0,r-s,s-r,p+q-r+s}
        square = {0,r*s-l*l-1,-p*s+q*r-2,p*s-q*r+2}
    else:
        C = S.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,1]])
        X = sum((v*S.kronecker_product(a,b) for v,(a,b) in
                 zip((r,s,p,q),product(basis[:2],repeat=2))),S.zeros(4))
        tail = 2*S.kronecker_product(basis[1],basis[1])
        rem = {0,-2*s,-2*p}
        square = {0,r*r-l*l-1,-2*p*s+2*q*r-2}
    N = J*C
    assert N*N == S.eye(4)+tail
    assert set((X*N-N*X).applyfunc(S.expand)) == rem
    assert set((X*X-N*N-l*l*S.eye(4)).applyfunc(S.expand)) == square


def verify_colons(kind):
    x = S.Symbol("x")
    r,l = (x+1/x)/2,(x-1/x)/2
    top = {w:S.cancel(v) for w,v in full_top(kind,r,l).items()}
    assert all(v == top[w[1:]+w[:1]] for w,v in top.items())
    factors = [x,x-1,x+1,x*x+1]
    @cache
    def unit(v):
        if not v:
            return False
        p,q = S.fraction(S.cancel(v))
        for side in (p,q):
            poly = S.Poly(side,x,domain=S.QQ)
            for atom in factors:
                factor = S.Poly(atom,x,domain=S.QQ)
                while poly.degree() and poly.rem(factor).is_zero:
                    poly = poly.exquo(factor)
            if poly.degree():
                return False
        return True
    def rank(rows):
        mat = list(rows)
        r = 0
        while mat and mat[0]:
            piv = next(((i,j) for i,row in enumerate(mat) for j,val in enumerate(row) if unit(val)),None)
            if piv is None:
                assert not any(S.cancel(v) for row in mat for v in row)
                break
            i,j = piv
            row = mat.pop(i)
            mat = [[S.cancel(v-vv[j]*row[k]/row[j]) if vv[j] and row[k] else v
                    for k,v in enumerate(vv) if k!=j] for vv in mat]
            r += 1
        return r
    @cache
    def term(w):
        return [top[w+t] for t in product(range(4),repeat=4-len(w))]
    @cache
    def ideal(m,d):
        return [term(w+(i,)) for i in range(4) if m&(1<<i) for w in product(range(4),repeat=d-1)]
    if kind=="ts":
        table=[(1,0,0,1),(4,0,2,8),(8,0,3,4),(5,1,2,9),(9,1,3,5),(13,5,3,13),(15,13,1,15)]
    else:
        table=[(1,0,0,1),(5,1,2,5),(7,5,1,7),(15,7,3,15)]
    sizes = {m:[0]+[rank(ideal(m,d)) for d in range(1,5)] for m in [0]+[t[0] for t in table]}
    assert sizes[15] == [0,4,6,4,1]
    for m,sub,j,col in table:
        assert m==sub+(1<<j) and not sub&(1<<j)
        plus = [term((i,j)) for i in range(4) if col&(1<<i)]
        assert rank(ideal(sub,2)+plus) == sizes[sub][2]
        delta = [b-a for a,b in zip(sizes[sub],sizes[m])]
        assert [a-b for a,b in zip((1,4,6,4,1),delta[1:]+[0])] == sizes[col]
    words = list(product(range(4),repeat=2))
    assert rank([[top[ij+tail]+top[ij[::-1]+tail] for tail in words] for ij in words]) == 6


if __name__=="__main__":
    for kind in ("ts","tt"):
        native_schur(kind)
        verify_colons(kind)
    print("PASS: transverse tangent binary centers, both one-parameter families are uniformly Koszul Frobenius")
