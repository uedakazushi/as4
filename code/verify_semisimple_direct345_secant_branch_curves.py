"""Projective split-plane certificates on two nonvertical curves of (RP1)."""
from sympy import Matrix, Poly, QQ, Symbol, cancel, diag, discriminant, groebner, prem, rem, resultant, symbols
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from verify_semisimple_direct345_secant_one import Specialization, nullspace, relations


def check_nodes(field,checks,r,nodes,reverse_transpose=False):
    zero,one = field.zero,field.one
    def cv(expr):
        n,d = cancel(expr).as_numer_denom()
        return checks.divide(field.convert(n),field.convert(d),field)
    def divide(x,y):
        return checks.divide(x,y,field)
    def dot(p,q):
        return sum((v*w for v,w in zip(p,q)),zero)
    def line(rows):
        vectors = nullspace(rows,field,checks)
        assert len(vectors)==1
        return vectors[0]
    def wedge(p,q):
        return p[0]*q[1]-p[1]*q[0]
    def locate(p,q):
        i, = [i for i,(l,m) in enumerate(nodes) if not wedge(p,l) and not wedge(q,m)]
        l,m = nodes[i]
        alpha = divide(p[0],l[0])
        j = 0 if m[0] else 1
        beta = divide(q[j],m[j])
        divide(one,alpha)
        divide(one,beta)
        return i,divide(beta,alpha)
    gram = diag(r[[0,1,4,5],:4].inv(),Matrix([[0,1],[-1,0]]))
    matrices = [[[cv(r[4*i+j,s]) for j in range(4)] for i in range(4)] for s in range(6)]
    pairing = [[cv(gram[i,j]) for j in range(6)] for i in range(6)]
    def evaluation(node,transposed):
        l,m = node
        return [[dot(l+m,[M[j][i] if transposed else M[i][j] for i in range(4)])
                 for j in range(4)] for M in matrices]
    def point(rows,reverse_columns=False):
        n = (line([row[::-1] for row in rows[:4]])[::-1] if reverse_columns
             else line(rows[:4]))
        first = [dot(row[:2],n[:2]) for row in rows[4:]]
        second = [dot(row[2:],n[2:]) for row in rows[4:]]
        j = next(i for i in range(2) if first[i])
        square = divide(-second[j],first[j])
        divide(one,square)
        assert all(not (square*x+y) for x,y in zip(first,second))
        for block in (n[:2],n[2:]):
            divide(one,next(x for x in block if x))
        return square,n
    def next_plane(coeffs,right):
        blocks = []
        for start in (0,2):
            block = [[dot(coeffs,[M[i][j] for M in matrices]) for j in (start,start+1)]
                     for i in (start,start+1)]
            blocks.append(line(block if right else list(zip(*block))))
        return locate(*blocks)[0]
    successors = []
    for node in nodes:
        rows = evaluation(node,False)
        square,n = point(rows)
        left = evaluation(node,True)
        if reverse_transpose:
            left = left[3::-1]+left[4:]
        assert point(left,reverse_transpose)[0]==square
        successor,scale = locate(n[:2],n[2:])
        next_square,_ = point(evaluation(nodes[successor],False))
        assert next_square*square==scale**2
        coeffs = line(list(zip(*rows[:4])))+[zero,zero]
        hyperplane = next_plane(coeffs,True)
        syzygies = nullspace(rows[4:],field,checks)
        assert len(syzygies)==2
        products = [[dot(row[:2],v[:2])+square*dot(row[2:],v[2:]) for row in rows[:4]]
                    for v in syzygies]
        assert len(nullspace(products,field,checks))==3
        common = next(row for row in products if any(row))+[zero,zero]
        coeffs = [dot(row,common) for row in zip(*pairing)]
        intersection = next_plane(coeffs,False)
        successors.append((successor,hyperplane,intersection))
    return successors


def zero_curve():
    a,d = Symbol("a"),Symbol("d")
    base = QQ.frac_field(a)
    field = MonogenicFiniteExtension(Poly(d*d-2,d,domain=base))
    checks = Specialization(base)
    zero,one,root = field.zero,field.one,field.generator
    cv = field.convert
    param = cv(a)
    nodes = []
    for D in (root,-root):
        V = -D*param/(D+one)
        U = D*param
        nodes.extend([([one,U],[one,V]),([one,U],[cv(2*a*a-1),V]),
                      ([one,(cv(2)+D)*param],[one,zero]),
                      ([one,-(cv(2)+D)*param],[zero,one])])
    maps = check_nodes(field,checks,relations(1/(2*a*a)-1,a,0),nodes)
    assert maps==[(6,3,1),(7,2,0),(0,5,3),(1,4,2),(2,7,5),(3,6,4),(4,1,7),(5,0,6)]
    assert checks.factors=={a,a-1,a+1,2*a*a-1}
    print("PASS c=0: eight split planes and all admissible specializations")


def discriminant_curve():
    t,d = Symbol("t"),Symbol("d")
    base = QQ.frac_field(t)
    field = MonogenicFiniteExtension(Poly(d*d+1,d,domain=base))
    checks = Specialization(base)
    a,D = (t*t-1)/(2*t),(t*t+1)/(2*t)
    k,c = -a*a/D**2,d*(a*a-1)/D
    v = -(t*t+1)/(t*t-1)
    slopes = [(D,v/t),(-D,t*v),
              (d*(t*t+1)/(2*t*t),d*v),(-d*(t*t+1)/2,d*v)]
    def lift(expr):
        n,den = cancel(expr).as_numer_denom()
        return checks.divide(field.convert(n),field.convert(den),field)
    nodes = [([field.one,lift(x)],[field.one,lift(y)]) for x,y in slopes]
    coordinate_factors = checks.factors.copy()
    maps = check_nodes(field,checks,relations(k,a,c),nodes)
    alternate = Specialization(base)
    assert check_nodes(field,alternate,relations(k,a,c),nodes,True)==maps
    assert maps==[(2,3,0),(3,2,1),(1,0,2),(0,1,3)]
    assert coordinate_factors | (checks.factors & alternate.factors)=={
        t,t-1,t+1,t*t+1,t*t-2*t-1,t*t+2*t-1}
    print("PASS (kappa+1)a^2+kappa=0: four split planes, entire admissible curve")


def incidence():
    """Binary resultants before specialization, including roots at infinity."""
    k,a,c,u,v,d = symbols("k a c u v d")
    h = (k+1)*a*a
    r = relations(k,a,c)
    p = Matrix([[1,u,1,v]])
    left = Matrix.vstack(*(p*r[:,j].reshape(4,4) for j in range(4))).det(method="domain-ge")
    F = (k+1)*u*u-1
    J = c*(k*v*v+1)-2*a*(2*k+1)*v
    coef = c*c-(2*k+1)*(2*a*a-1/(k+1))
    def reduced(expr,equation):
        n,den = cancel(expr).as_numer_denom()
        return cancel(rem(n,equation,c)/den)
    first = left.subs({k:d*d-1,u:1/d})
    conjugate = 4*a*a*d*d-a*a-1+2*a*c*d
    eq_d = coef.subs(k,d*d-1)
    assert not reduced(discriminant(first,v)-4*(a*a*d*d+d*d-1)*conjugate,eq_d)
    assert not reduced(conjugate*conjugate.subs(d,-d)-(a*a-1)**2,eq_d)
    assert not reduced(discriminant(J,v)-4*(2*k+1)*(h+k)/(k+1),coef)
    norm = 16*k*k*(a*a-1)**2*(2*k+1)**2*(2*h+k)**2
    assert not reduced(resultant(J,discriminant(left,u),v)-norm,coef)
    assert not reduced(resultant(J,resultant(F,left,u),v)-(k+1)**2*norm,coef)
    # Normalize the V block of an even relation by its left direction (1,v).
    # The first equation of (1,u) times the U block fixes its two coefficients.
    q,s = symbols("q s")
    relation = sum((r[:,j].reshape(4,4)*cf for j,cf in
                    enumerate((-k*v*q,q,-(k+1)*v*s,s))),Matrix.zeros(4))
    first_entry = (relation[0,0]+u*relation[1,0]).expand()
    weights = {q:first_entry.coeff(s),s:-first_entry.coeff(q)}
    X,Y = [e.subs(weights) for e in (relation[0,1],-relation[0,0])]
    Z,W = k*weights[q],-(k+1)*weights[s]
    first_target = c*(k*W**2+Z**2)-2*a*(2*k+1)*Z*W
    second_target = (k+1)*Y**2-X**2
    def numerator(expr):
        return cancel(expr).as_numer_denom()[0]
    on_first = {k:d*d-1,u:1/d}
    remainder = prem(numerator(first_target.subs(on_first)),numerator(first),v)
    assert not reduced(remainder,eq_d)
    remainder = numerator(reduced(prem(second_target,left,u),coef))
    assert not reduced(prem(remainder,J,v),coef)

    # Each geometric component of either finite etale cover meets this fiber.
    # It lies in the affine division charts used by the two identities above.
    sample = {k:1,a:QQ(5,2),c:6}
    f,j,det = [e.subs(sample) for e in (F,J,left)]
    assert Poly(j,v).degree()==2
    assert resultant(f,Poly(det,v).LC(),u) and resultant(j,Poly(det,u).LC(),v)
    for branch in (f,j):
        for pair in ((X,Y),(Z,W)):
            equations = [det,branch]+[e.subs(sample) for e in pair]
            assert list(groebner(equations,u,v,domain=QQ))==[1]
    print("PASS uniform incidence: two sets of four simple directions exchanged by the right kernel")


if __name__=="__main__":
    incidence()
    zero_curve()
    discriminant_curve()
