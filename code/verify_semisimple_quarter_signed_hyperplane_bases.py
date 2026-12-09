"""Two complementary-degree branches for the quarter-root 3+1 eigenvalue split."""
from itertools import combinations, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

I = sp.I
S = sp.Matrix([[0, 1], [1, 0]])
D = sp.diag(1, -1)
C = sp.symbols("c:8")
T = sp.Matrix(4, 2, lambda ij, k: C[2*ij+k])
V = sp.Matrix(4, 2, lambda ij, k: C[4*k+ij])


def orthogonal(column):
    return sp.Matrix.hstack(*column.T.nullspace())


def coefficients(entries, variables):
    return sp.linear_eq_to_matrix(list(entries), variables)[0]


def native(words, word, coefficient):
    for _ in range(4):
        assert sp.expand(words.setdefault(word, coefficient)-coefficient) == 0
        coefficient = sp.expand((I if word[-1] == 3 else -I)*coefficient)
        word = word[-1:]+word[:-1]


def pure_four():
    words = {}
    free = []
    for word in product(range(2), repeat=4):
        if word in words:
            continue
        orbit = {word[j:]+word[:j] for j in range(4)}
        coefficient = 0
        if len(orbit) == 4:
            coefficient = sp.Symbol("f"+"".join(map(str, word)))
            free.append(coefficient)
        native(words, word, coefficient)
    return sp.Matrix(4,4,lambda p,q: words[p//2,p%2,q//2,q%2]),free


def matrices(h, isolated=False):
    H = sp.Matrix([[0, 1], [-I, 0]]) if isolated else sp.diag(h, -I/h)
    J = (I*D if isolated else D)*H
    Q = (H*S).T
    K = J.inv()*Q.T
    assert J**2 == H**2 and sp.cancel(J.det()-I) == 0
    assert J*K*J.T == I*K and K == -K.T
    assert (H*Q*H.T+I*Q).applyfunc(sp.cancel) == sp.zeros(2)
    assert (J*Q*J.T-I*Q).applyfunc(sp.cancel) == sp.zeros(2)
    return H,J,Q,K


def shear(Q,K):
    def at(row, ell):
        i,j,k = row//4,row//2%2,row%2
        return Q[i,j]*int(k==ell)+K[i,k]*int(j==ell)-I*Q[j,k]*int(i==ell)
    return sp.Matrix(8, 2, at)


def filtered(h, isolated, extra, four_free):
    _,J,Q,K = matrices(h, isolated)
    P = orthogonal(Q.reshape(4,1))
    constraints = coefficients(P.T*(T+I*V*J.T), C)
    shift = shear(Q,K)
    reps = sp.Matrix.hstack(shift,*[sp.eye(8).col(i) for i in extra])
    assert (constraints*reps).applyfunc(sp.cancel) == sp.zeros(6,reps.cols)
    assert reps.rank() == reps.cols == 8-constraints.rank()
    pure,free = pure_four()
    quartics = coefficients(P.T*pure*P, free)
    assert set(four_free) == {j for j in range(3) if quartics.col(j)==sp.zeros(9,1)}
    assert 3-quartics.rank() == len(four_free)
    if extra:
        correction = V.subs(dict(zip(C,sp.eye(8).col(extra[0]))))
        assert correction*(-I*K).inv()*correction.T == sp.zeros(4)


def max_minor_gcd(matrix, size, variable):
    mat = DomainMatrix.from_Matrix(matrix, extension=True).to_field()
    answer = None
    for rows in combinations(range(matrix.rows),size):
        for cols in combinations(range(matrix.cols),size):
            value = mat.extract(rows,cols).det()
            if not value:
                continue
            numerator = sp.fraction(sp.cancel(mat.domain.to_sympy(value)))[0]
            poly = sp.Poly(numerator,variable,extension=I)
            answer = poly if answer is None else answer.gcd(poly)
            if answer.degree()==0:
                return sp.Integer(1)
    return answer.monic().as_expr()


def cubic_matrix(Q,a):
    P = orthogonal(Q.reshape(4,1))
    Y = orthogonal(a.col_join(-I*a))
    return coefficients(P.T*T.row_join(I*V)*Y,C)


def source(a,H,cubic,quartic):
    words = {}
    q = -S*H.T
    pure,free = pure_four()
    pure = pure.subs(dict(zip(free,quartic)))
    for i,j in product(range(2),repeat=2):
        native(words,(i,j,3,3),q[i,j])
        native(words,(i,3,j,3),S[i,j])
        for k in range(2):
            native(words,(i,j,k,2),cubic[4*i+2*j+k])
    for i in range(2):
        native(words,(i,2,2,2),a[i])
    for p,b in product(range(4), repeat=2):
        native(words,(p//2,p%2,b//2,b%2),pure[p,b])
    return words


def last_rows(a,H,cubic,quartic):
    words = source(a,H,cubic,quartic)
    pairs = [(3,3),(2,2)]+[w for w in product(range(4),repeat=2) if w not in ((3,3),(2,2))]
    M = sp.Matrix([[words.get(p+q,0) for q in pairs] for p in pairs])
    R = M.T.rref()[0]
    assert R.rank()==6 and R[:2,:2]==sp.eye(2)
    return [{p:R[j,k] for k,p in enumerate(pairs)} for j in range(2)]


def cubic_branches():
    h = sp.Symbol("h")
    d = sp.Symbol("d")
    x = sp.Matrix([1,0])
    Q = matrices(h)[2]
    for a,expected in [(x,(h**4-1)*(h**2+I)),(sp.Matrix([1,1]),h**2+I)]:
        value = max_minor_gcd(cubic_matrix(Q,a),8,h)
        assert sp.expand(value-expected)==0
    u,v = sp.symbols("u v",nonzero=True)
    for h in (sp.Integer(1),sp.Integer(-1),I,-I):
        H,_,Q,_ = matrices(h)
        cubic = sp.Matrix([0,0,0,-1,0,-I/h**2,1,0])
        B = cubic_matrix(Q,x)
        assert B.rank()==7 and B*cubic==sp.zeros(9,1)
        four = sp.Matrix([v,0,0]) if h**2==1 else sp.Matrix([0,0,v])
        rt,rz = last_rows(x,H,u*cubic,four)
        assert rz[1,1]==-u and rt[1,2]!=0 and rt[2,1]!=0
    H,_,Q,_ = matrices(None,True)
    pure,free = pure_four()
    P = orthogonal(Q.reshape(4,1))
    assert coefficients(P.T*pure*P,free).rank()==3
    for a in (sp.Matrix([1,d]),sp.Matrix([1,0]),sp.Matrix([0,1])):
        alpha,beta = a
        c = sp.Matrix([beta,I*alpha,-I*alpha,-I*beta,I*alpha,I*beta,-I*beta,alpha])
        mat = cubic_matrix(Q,a)
        assert mat*c == sp.zeros(9,1) or (mat*c).applyfunc(sp.expand)==sp.zeros(9,1)
        assert max_minor_gcd(mat,7,d)==1
        rt,rz = last_rows(a,H,u*c,sp.zeros(3,1))
        assert rz[0,1] == I*u and rz[1,0] == -I*u
        left = sp.Matrix([rt[0,2],rt[1,2]])
        right = sp.Matrix([rt[2,0],rt[2,1]])
        for b in (left,right):
            wedge = sp.expand(sp.Matrix.hstack(a,b).det()/u)
            norm = (a.T*Q.inv()*a)[0]
            assert sp.factor(wedge/norm) in (1,-1,I,-I)
        # The commutative specialization modulo the line a kills Q at the two exceptional norms.
        p = sp.Matrix([-beta,alpha])
        assert sp.expand((p.T*Q*p)[0]+I*(a.T*Q.inv()*a)[0])==0


def cubic_covariance():
    p,q,alpha,delta = sp.symbols("p q alpha delta")
    a = sp.Matrix([alpha,delta])
    Q = sp.diag(1,-I)
    def c(v):
        x,y = v
        return sp.Matrix([y,I*x,-I*x,-I*y,I*x,I*y,-I*y,x])
    for g in (sp.Matrix([[p,q],[I*q,p]]),D):
        assert (g*Q*g.T-(g*Q*g.T)[0,0]*Q).applyfunc(sp.expand)==sp.zeros(2)
        assert (sp.kronecker_product(g,g,g)*c(a)-g.det()*c(g*a)).applyfunc(sp.expand)==sp.zeros(8,1)
    # Reconstruct the unique shear action from the highest cubic orbit.
    words = {}
    for j in range(2):
        native(words,(j,2,2,2),a[j])
    v = sp.Matrix([p,q])
    def change(word):
        total = 0
        for j in range(4):
            if word[j]==2:
                continue
            total += v[word[j]]*words.get(word[:j]+(2,)+word[j+1:],0)
        return sp.expand(total)
    assert sp.Matrix(2,2,lambda u,w:change((u,w,2,2))) == (a*v.T-I*v*a.T).applyfunc(sp.expand)
    assert sp.Matrix(2,2,lambda u,w:change((u,2,w,2))) == (a*v.T-v*a.T).applyfunc(sp.expand)


def main():
    h = sp.Symbol("h")
    _,J,Q,K = matrices(h)
    sh = shear(Q,K)
    for k in range(2):
        entries = [sp.fraction(sp.cancel(v))[0] for v in sh.col(k)]
        assert sp.Poly(sp.gcd_list(entries),h).degree()==0
    four,free = pure_four()
    P = orthogonal(Q.reshape(4,1))
    mat = coefficients(P.T*four*P,free)
    factors = [sp.Poly(sp.gcd_list(list(mat.col(k))),h,extension=I).monic().as_expr() for k in range(3)]
    assert factors == [h**2-1,1,h**2+1]
    assert all(sum(bool(mat[r,c]) for c in range(3))<=1 for r in range(9))
    j,k = J.diagonal()
    resonances = [-I*j,-I*k,I*j**2*k,I*j*k**2]
    assert set().union(*(sp.solve(a-1,h) for a in resonances))=={1,-1,I,-I}
    for root,extra,f in [(sp.Integer(1),[7],[0]),(sp.Integer(-1),[],[0]),(I,[0],[2]),(-I,[],[2])]:
        filtered(root,False,extra,f)
    filtered(None,True,[],[])
    cubic_branches()
    cubic_covariance()
    print("PASS quarter-root hyperplanes, both complementary degrees, universal exceptional minors, all normal forms and filtration gates")


if __name__=="__main__":
    main()
