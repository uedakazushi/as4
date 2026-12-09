"""Full Frobenius form and the closed Koszul filtration of the B2s zw family."""
from itertools import combinations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_two_point_b2s_word_model import word_model
from scalar_quarter_two_point_b2s_zw_final_family import family


s = sp.symbols("s")
i = sp.I
x,y,z,w = sp.eye(4).columnspace()


def dm(m):
    return DomainMatrix.from_Matrix(m,extension=True).to_field()


def rank_on_chart(m, expected):
    assert dm(m).rank()==expected
    common = sp.Poly(0,s,extension=i)
    rows = sorted(combinations(range(m.rows),expected),
                  key=lambda js:sum(sum(bool(e) for e in m.row(j)) for j in js))
    cols = sorted(combinations(range(m.cols),expected),
                  key=lambda js:sum(sum(bool(e) for e in m.col(j)) for j in js))
    for aa in rows:
        for bb in cols:
            sub = dm(m.extract(aa,bb))
            value = sub.det()
            if not value:
                continue
            common = common.gcd(sp.Poly(sub.domain.to_sympy(value),s,extension=i))
            gate = sp.Poly((3*s+1)*(2*s+1),s,extension=i)**common.degree()
            if common.gcd(gate).degree()==common.degree():
                return
    raise AssertionError(("additional rank drop",m.shape,expected,common))


def matrices():
    b = s+1
    vals = family(s,b)
    quartic = {word:sp.expand(f.xreplace(vals)) for word,f in word_model("zw").items()}
    words = ["".join(q) for q in product("xyzw",repeat=2)]
    M = sp.Matrix([[quartic[a+c] for c in words] for a in words])
    K = sp.zeros(6,16)
    for j,word in enumerate(["wz","wy","zw","yw","wx","yy"]):
        K[j,words.index(word)]=1
    K[4,:] = -K[4,:]+s*K[1,:]+(b+s)*K[0,:]
    R = K*M
    gram = R*K.T
    determinant = -(3*s+1)**2
    assert sp.expand(gram.det(method="domain-ge")-determinant)==0
    residual = R.T*gram.adjugate()*R+determinant*M
    assert residual.applyfunc(sp.expand)==sp.zeros(16)
    P = sp.zeros(6,16)
    for j,word in enumerate(["xx","xz","yy","yw","xw","zw"]):
        P[j,words.index(word)]=P[j,words.index(word[::-1])]=1
    assert sp.expand((R*P.T).det(method="domain-ge")-3*(-1+i)*(3*s+1)**3*(2*s+1))==0
    return [sp.Matrix(4,4,row) for row in R.tolist()]


def filtration(R):
    def left(a):
        return sp.Matrix.vstack(*[a.T*f for f in R])
    def right(a):
        return sp.Matrix.vstack(*[a.T*f.T for f in R])
    c0 = x-s*y-(2*s+1)*z
    c1 = x-(s+(1+i)/2)*y-(2*s+(3+i)/2)*z
    c2 = y-(2*s+1)*w
    c3 = x-(s+(1-i)/2)*y-(2*s+1)*(s+sp.Rational(1,2)-i)*w
    planes = [[w,c0],[w,c1],[z,c2],[z,c3]]
    for j,V in enumerate([[w],[z],*planes]):
        degree_two = sp.Matrix.hstack(*map(left,V))
        degree_three = sp.Matrix.vstack(*map(right,V))
        rank_on_chart(degree_two,3 if j<2 else 5)
        rank_on_chart(degree_three,3 if j<2 else 4)
    assert left(w)*w==left(z)*z==sp.zeros(6,1)
    for j,(a,g) in enumerate(planes):
        target = sp.Matrix.hstack(*planes[(j+1)%4])
        assert dm(left(a).row_join(left(g)*target)).rank()==3
    for j,k in [(0,2),(2,0)]:
        evals = sp.Matrix.hstack(*map(left,planes[j])).T
        coeffs = dm(evals).nullspace(divide_last=True).to_Matrix().row(0)
        denom = sp.lcm([sp.denom(sp.cancel(a)) for a in coeffs])
        coeffs = [sp.cancel(a*denom) for a in coeffs]
        content = sp.gcd_list(coeffs,s,extension=i)
        Q = sum((sp.cancel(a/content)*r for a,r in zip(coeffs,R)),sp.zeros(4)).applyfunc(sp.expand)
        assert (sp.Matrix.hstack(*planes[j]).T*Q).applyfunc(sp.expand)==sp.zeros(2,4)
        assert (Q*sp.Matrix.hstack(*planes[k])).applyfunc(sp.expand)==sp.zeros(4,2)
        rank_on_chart(Q,2)


if __name__=="__main__":
    filtration(matrices())
    print("PASS all B2s zw closed fibers, rank-six tensor, four cyclic colons, two opposite binary forms")
