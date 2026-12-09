"""Order-three markings on central CY extensions, including two differential limits."""
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks

a,b,c,d = V = sp.symbols("a b c d")
def relations(H):
    matrix = sp.zeros(16,6)
    for col,(u,v) in enumerate([(0,1),(0,2),(0,3),(1,2),(2,3),(3,1)]):
        matrix[4*u+v,col],matrix[4*v+u,col] = 1,-1
        if col>=3:
            cut = H.diff((d,b,c)[col-3])
            q = sp.hessian(cut,V)/2
            matrix[:,col] -= q.reshape(16,1)
    return matrix

def good_reduction(H,g,p=97):
    R = relations(H)
    def entry(i,j):
        return int(sp.numer(R[i,j]))*pow(int(sp.denom(R[i,j]))*g[i%4],-1,p)
    return DomainMatrix.from_Matrix(sp.Matrix(16,6,entry)).convert_to(sp.GF(p))

def monomials(weights,r):
    terms = set()
    for m in product(range(4),repeat=4):
        if sum(m)!=3 or m[0]==3:
            continue
        if (sum(i*j for i,j in zip(weights,m))+r+weights[0])%3==0:
            terms.add(sp.prod(x**e for x,e in zip(V,m)))
    return terms

def main():
    for j in range(3):
        weights = (0,0,1,2) if not j else (j,0,0,-j)
        current = monomials(weights,0)
        expected = ({a*a*b,a*b*b,b**3,a*c*d,b*c*d,c**3,d**3} if not j
                    else {d*b*b,d*b*c,d*c*c,a*a*b,a*a*c,a*d*d})
        assert current == expected
        for r in (1,2):
            pure = {m for m in monomials(weights,r) if not m.has(a)}
            if j==0:
                assert pure in ({b*b*c,c*c*d,d*d*b},{b*b*d,c*c*b,d*d*c})
                H=sum(pure)
                assert sp.expand(sum(H.diff(x) for x in (b,c,d))-(b+c+d)**2)==0
            else:
                assert pure in ({b**3,b*b*c,b*c*c,c**3,d**3},{d*d*b,d*d*c})
    w=35
    assert w**2%97==61 and w**3%97==1
    for v in (w,w*w%97):
        t=pow(v,-1,97)
        assert theta_ranks(good_reduction(a*a*b+b**3/3+c**3/3,(1,1,v,t)))==(44,42)
        assert theta_ranks(good_reduction(b*c*d+a*a*(b+c)+a*d*d,(v,1,1,t)))==(44,44)
    print("PASS nine marking weights, gradient square exclusions, four full Grassmann ranks mod 97.")

if __name__=="__main__":
    main()
