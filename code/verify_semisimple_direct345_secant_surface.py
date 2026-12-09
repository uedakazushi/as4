"""Exact identities on both incidence branches of the full invertible secant."""
from flint import fmpz_mpoly_ctx
import sympy as sp

from verify_semisimple_direct345_secant_axis import relations

symbols = sp.symbols("u v c a k")
U,V,C,A,K = symbols
ring = fmpz_mpoly_ctx.get(tuple(map(str,symbols)),"lex")
u,v,c,a,k = ring.gens()


def convert(expression):
    terms = sp.Poly(expression,*symbols,domain=sp.ZZ).terms()
    return ring.from_dict({degree:int(value) for degree,value in terms})


def coefficients(poly,variable):
    pieces = [{} for _ in range(poly.degrees()[variable]+1)]
    for monomial,value in poly.terms():
        degree = list(monomial)
        power = degree[variable]
        degree[variable] = 0
        pieces[power][tuple(degree)] = value
    return [ring.from_dict(piece) for piece in pieces]


def pseudo_remainder(poly,divisor,variable):
    """Reduce after multiplying by powers of the leading coefficient."""
    if not poly:
        return poly
    terms = coefficients(poly,variable)
    divisor_terms = coefficients(divisor,variable)
    while len(terms)>=len(divisor_terms):
        leading = terms.pop()
        if not leading:
            continue
        shift = len(terms)+1-len(divisor_terms)
        terms = [term*divisor_terms[-1] for term in terms]
        for power,term in enumerate(divisor_terms[:-1]):
            terms[shift+power] -= leading*term
    generator = ring.gen(variable)
    return sum((term*generator**i for i,term in enumerate(terms)),ring.constant(0))


def dot(xs,ys):
    return sum(x*y for x,y in zip(xs,ys))


def wedge(xs,ys):
    return xs[0]*ys[1]-xs[1]*ys[0]


def kernel_chart(rows):
    """The four signed minors of the first three even rows."""
    def minor(columns):
        (x,y,z),(p,q,r),(b,c,d) = [[row[j] for j in columns] for row in rows[:3]]
        return x*(q*d-c*r)-y*(p*d-r*b)+z*(p*c-b*q)
    return [(-1)**i*minor([j for j in range(4) if j!=i]) for i in range(4)]


def verify():
    r = relations(K,A,C)
    matrices = [[[convert(r[4*i+j,s]) for j in range(4)] for i in range(4)] for s in range(6)]
    def evaluation(transpose):
        return [[dot([1,u,1,v],[m[j][i] if transpose else m[i][j] for i in range(4)])
                 for j in range(4)] for m in matrices]
    left_rows,right_rows = evaluation(False),evaluation(True)
    even = sp.Matrix.vstack(*(sp.Matrix([[1,U,1,V]])*r[:,j].reshape(4,4) for j in range(4)))
    det = even.det(method="domain-ge")
    first = (K+1)*U**2-1
    second = C*(K*V**2+1)-2*A*(2*K+1)*V
    h = (K+1)*A**2
    equation = (K+1)*C**2-(2*K+1)*(2*h-1)
    # Both U coordinates are nonzero on the remaining locus h != 1.
    axis_factor = -K*(2*K+1)**2*(h-1)*(2*h+K)
    for power,den in [(0,(K+1)**2),(2,1)]:
        res = sp.resultant(second,sp.Poly(det,U).nth(power),V)
        assert sp.cancel(sp.rem(den*res-axis_factor,equation,C))==0

    determinant,coef = convert(det),convert(equation)
    branch_polys = [convert(first),convert(second)]
    def on_branch(poly,index):
        outer,inner = (1,0) if index==0 else (0,1)
        residue = pseudo_remainder(poly,determinant,outer)
        residue = pseudo_remainder(residue,branch_polys[index],inner)
        assert not pseudo_remainder(residue,coef,2)
    def branch_value(coords,index):
        x,y,z,w = coords
        if index==0:
            return (k+1)*y*y-x*x
        return c*(k*w*w+z*z)-2*a*(2*k+1)*w*z

    charts = []
    odd = []
    for rows in (left_rows,right_rows):
        n = kernel_chart(rows)
        charts.append(n)
        odd.append([[dot(row[:2],n[:2]),dot(row[2:],n[2:])] for row in rows[4:]])
    for index in range(2):
        for n,values in zip(charts,odd):
            on_branch(wedge(*values),index)
            on_branch(branch_value(n,1-index),index)
        on_branch(wedge(odd[0][0],odd[1][0]),index)

    # b lies in the odd kernel. Multiply the common product by the
    # denominator of s^2 so its components remain integral polynomials.
    b = [0,u,(k+1)*u,-1]
    assert all(not dot(row,b) for row in left_rows[4:])
    denom,negative_numer = odd[0][0]
    common = [denom*dot(row[:2],b[:2])-negative_numer*dot(row[2:],b[2:])
              for row in left_rows[:4]]
    adj = r[[0,1,4,5],:4].adjugate()
    coeffs = [dot([convert(entry) for entry in row],common) for row in adj.T.tolist()]
    blocks = [[[dot(coeffs,[m[i][j] for m in matrices[:4]]) for j in (s,s+1)]
               for i in (s,s+1)] for s in (0,2)]
    next_plane = [x for block in blocks for x in (block[1][0],-block[0][0])]
    for index in range(2):
        for block in blocks:
            on_branch(wedge(*block),index)
        on_branch(branch_value(next_plane,index),index)

    # This fiber meets all components of the finite etale incidence cover.
    # Verify all charts and all leading coefficients needed for division.
    sample = {K:1,A:sp.Rational(5,2),C:6}
    def at_sample(poly):
        return sum(int(val)*U**i*V**j*6**ic*sample[A]**ia
                   for (i,j,ic,ia,_),val in poly.terms())
    det0 = det.subs(sample)
    for index,branch in enumerate((first,second)):
        f = branch.subs(sample)
        outer,inner = (V,U) if index==0 else (U,V)
        assert sp.degree(f,inner)==2 and sp.resultant(f,sp.Poly(det0,outer).LC(),inner)
        tests = [*charts, *[[val] for values in odd for val in values[0]],
                 *[[row[0] for row in block] for block in blocks]]
        for test in tests:
            assert list(sp.groebner([det0,f,*map(at_sample,test)],U,V,domain=sp.QQ))==[1]
    print("PASS both branches: left/right point lines, square, successor and intersection kernels")

    # A normalized simultaneous interchange identifies c with -c.
    p,q = sp.symbols("p q",nonzero=True)
    swap = sp.Matrix([[0,1/p,0,0],[p,0,0,0],[0,0,0,-1/q],[0,0,q,0]])
    image = sp.kronecker_product(swap,swap)*r
    target = r.subs(C,-C)
    pivots = [10,11,14,15,2,7]
    assert sp.factor(target[pivots,:].det()) in (K*(K+1),-K*(K+1))
    difference = image-target*target[pivots,:].inv()*image[pivots,:]
    for entry in difference:
        numerator = sp.cancel(entry).as_numer_denom()[0]
        assert not sp.rem(sp.rem(numerator,p*p+K+1,p),q*q-K,q)
    assert swap**2==sp.diag(1,1,-1,-1)
    print("PASS secant simultaneous interchange and its square")


if __name__=="__main__":
    verify()
