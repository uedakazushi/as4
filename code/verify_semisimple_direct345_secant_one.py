"""Exact split-plane certificate for kappa=1 and its finite specialization support."""
from functools import lru_cache
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix

from verify_semisimple_direct345_secant_axis import relations

t,z = sp.symbols("t z")


class Specialization:
    """Record the roots removed by rational arithmetic in the two quartic algebras."""
    def __init__(self, base, fiber=None):
        self.base = base
        self.fiber = fiber
        self.factors = set()
        self.seen = set()

    def unit(self, value):
        assert value != 0
        if not self.base.is_FractionField:
            return
        value = sp.cancel(value)
        if value in self.seen:
            return
        self.seen.add(value)
        for polynomial in sp.fraction(value):
            if self.fiber is None:
                self.factors.update(f for f,_ in sp.factor_list(polynomial)[1])
            else:
                assert sp.degree(sp.gcd(polynomial,self.fiber,t),t)==0

    def defined(self, value):
        self.unit(sp.cancel(value).as_numer_denom()[1])

    def divide(self, x, y, field):
        assert y
        if self.base.is_FractionField and self.fiber is None:
            # Multiplication by y in the monic quartic algebra is invertible
            # in every fiber where its norm remains nonzero and defined.
            norm = y.rep.resultant(field.mod)
            self.unit(self.base.to_sympy(norm))
        return x/y


def nullspace(rows, field, checks):
    rows = [list(row) for row in rows]
    width = len(rows[0])
    pivots = []
    for j in range(width):
        i = len(pivots)
        pivot = next((k for k in range(i,len(rows)) if rows[k][j]),None)
        if pivot is None:
            continue
        rows[i],rows[pivot] = rows[pivot],rows[i]
        inverse = checks.divide(field.one,rows[i][j],field)
        rows[i] = [v*inverse for v in rows[i]]
        for k,row in enumerate(rows):
            if k!=i and row[j]:
                rows[k] = [x-row[j]*y for x,y in zip(row,rows[i])]
        pivots.append(j)
    basis = []
    for j in range(width):
        if j not in pivots:
            v = [field.zero]*width
            v[j] = field.one
            for i,p in enumerate(pivots):
                v[p] = -rows[i][j]
            basis.append(v)
    return basis


def root_fields(modulus, checks):
    if checks.fiber is None:
        factors = modulus.factor_list()[1]
        if checks.base.is_FractionField:
            assert len(factors)==1
        for factor,multiplicity in factors:
            assert multiplicity==1
            field = MonogenicFiniteExtension(factor)
            yield field,field.convert,field.generator
        return

    # Represent the roots of the coefficient and direction quartics jointly
    # over QQ, so every embedding of the special coefficient is checked.
    Y = sp.Symbol("Y")
    numerator,denominator = sp.fraction(sp.cancel(modulus.as_expr()))
    checks.unit(denominator)
    direction = sp.rem(numerator.subs(z,Y-2*t),checks.fiber,t)
    sequence = sp.subresultants(checks.fiber,direction,t)
    linear = sp.Poly(sequence[-2],t)
    assert linear.degree()==1
    h,l = linear.all_coeffs()
    joint = sp.Poly(sequence[-1],Y,domain=sp.QQ)
    assert joint.degree()==modulus.degree()*sp.degree(checks.fiber,t)
    assert joint.gcd(joint.diff()).degree()==0
    for factor,multiplicity in joint.factor_list()[1]:
        assert multiplicity==1
        field = MonogenicFiniteExtension(factor)
        theta = -field.convert(l)/field.convert(h)
        direction_root = field.generator-2*theta
        @lru_cache(None)
        def convert(expr):
            def evaluate(polynomial):
                return sum((field.convert(cf)*theta**i*direction_root**j
                            for (i,j),cf in sp.Poly(polynomial,t,z,domain=sp.QQ).terms()),field.zero)
            n,d = sp.cancel(expr).as_numer_denom()
            return evaluate(n)/evaluate(d)
        assert not convert(checks.fiber) and not convert(modulus.as_expr())
        yield field,convert,direction_root


def reduced_collision_nodes(condition, determinant, checks):
    """Return all geometric directions on the reduced fiber 2t^2+1=0."""
    Y,u,v = sp.symbols("Y u v")
    fiber = checks.fiber
    def reduced(expr):
        n,d = sp.cancel(expr).as_numer_denom()
        return sp.rem(n*sp.invert(d,fiber,t),fiber,t)
    equations = [fiber,reduced(determinant),reduced(condition),Y-u-7*v-31*t]
    for variable in (u,v,Y):
        order = [s for s in (t,u,v,Y) if s!=variable]+[variable]
        basis = sp.groebner(equations,*order,order='grevlex',domain=sp.QQ).fglm('lex')
        eliminant = sp.Poly(basis.polys[-1].as_expr(),variable,domain=sp.QQ)
        equations.append(eliminant.sqf_part().as_expr())
    basis = sp.groebner(equations,t,u,v,Y,order='grevlex',domain=sp.QQ).fglm('lex')
    assert len(basis.polys)==4
    coords = [s-b.as_expr() for s,b in zip((t,u,v),basis.polys)]
    assert all(expr.free_symbols<={Y} for expr in coords)
    modulus = sp.Poly(basis.polys[-1].as_expr(),Y,domain=sp.QQ)
    assert modulus.degree()==4 and modulus.gcd(modulus.diff()).degree()==0
    for factor,_ in modulus.factor_list()[1]:
        field = MonogenicFiniteExtension(factor)
        theta,U,V = map(field.convert,coords)
        @lru_cache(None)
        def convert(expr):
            def evaluate(f):
                return sum((field.convert(cf)*theta**j for (j,),cf in
                            sp.Poly(f,t,domain=sp.QQ).terms()),field.zero)
            n,d = sp.cancel(expr).as_numer_denom()
            return evaluate(n)/evaluate(d)
        assert not convert(fiber)
        yield field,convert,U,V


def direction_nodes(condition, determinant, checks):
    if checks.fiber==2*t*t+1:
        yield from reduced_collision_nodes(condition,determinant,checks)
        return
    u,v = sp.symbols('u v')
    base = checks.base
    # z=u+v. The cleared pseudo-remainder h(z)u+l(z) gives the inverse map.
    condition = sp.cancel(condition.subs(v,z-u))
    checks.defined(condition)
    quadratic = sp.Poly(sp.fraction(condition)[0],u)
    checks.unit(quadratic.LC())
    remainder = sp.Poly(sp.prem(determinant.subs(v,z-u),quadratic.as_expr(),u),u)
    assert remainder.degree()==1
    h,l = remainder.all_coeffs()
    common = sp.gcd(h,l)
    assert not common.has(z)
    checks.unit(common)
    h,l = sp.cancel(h/common),sp.cancel(l/common)
    eliminant = sp.Poly(sum(cf*(-l)**e[0]*h**(2-e[0]) for e,cf in quadratic.terms()),
                         z,domain=base)
    checks.unit(eliminant.LC())
    modulus = eliminant.monic()
    assert modulus.degree()==4
    checks.unit(modulus.discriminant())
    for cf in modulus.all_coeffs():
        checks.defined(cf)
    for field,cv,direction_root in root_fields(modulus,checks):
        U = checks.divide(-cv(l),cv(h),field)
        yield field,cv,U,direction_root-U


def check_component(rel, gram, a, c, transform, condition, determinant, checks):
    for field,cv,U,V in direction_nodes(condition,determinant,checks):
        zero,one = field.zero,field.one
        def divide(x,y):
            return checks.divide(x,y,field)
        def kernel(rows):
            return nullspace(rows,field,checks)
        def line(rows):
            basis = kernel(rows)
            assert len(basis)==1
            return basis[0]
        def dot(xs,ys):
            return sum((x*y for x,y in zip(xs,ys)),zero)
        matrices = [[[cv(m[i,j]) for j in range(4)] for i in range(4)] for m in rel]
        gram_rows = [[cv(gram[i,j]) for j in range(6)] for i in range(6)]

        def evaluation(x,y,transpose=False):
            p = [one,x,one,y]
            return [[dot(p,[m[j][i] if transpose else m[i][j] for i in range(4)])
                     for j in range(4)] for m in matrices]

        def member(x,y):
            # Rel[0:4] is the even evaluation. The second factor below is
            # D_L-D_R after dropping its first factor, at kappa=1.
            X,Y = cv(transform[0,0])+cv(transform[1,0])*x, cv(transform[0,1])+cv(transform[1,1])*x
            Z,W = cv(transform[2,2])+cv(transform[3,2])*y, cv(transform[2,3])+cv(transform[3,3])*y
            assert not ((cv(2)*Y*Y-X*X)*(cv(c)*(Z*Z+W*W)-cv(6*a)*Z*W))
            line(evaluation(x,y)[:4])

        def point(x,y,transpose=False):
            rows = evaluation(x,y,transpose)
            n = line(rows[:4])
            first = [dot(row[:2],n[:2]) for row in rows[4:]]
            second = [dot(row[2:],n[2:]) for row in rows[4:]]
            j = next(j for j in range(2) if first[j])
            square = divide(-second[j],first[j])
            for entry in (square,n[0],n[2]):
                divide(one,entry)
            assert all(square*p+q==zero for p,q in zip(first,second))
            return square,n

        def relation_matrix(coefficients):
            return [[dot(coefficients,[m[i][j] for m in matrices])
                     for j in range(4)] for i in range(4)]

        def split_kernel(matrix,right):
            slopes = []
            for i in range(2):
                block = [row[2*i:2*i+2] for row in matrix[2*i:2*i+2]]
                vec = line(block if right else list(zip(*block)))
                slopes.append(divide(vec[1],vec[0]))
            member(*slopes)

        member(U,V)
        square,n = point(U,V)
        reverse,_ = point(U,V,transpose=True)
        assert square==reverse
        x,y = divide(n[1],n[0]),divide(n[3],n[2])
        member(x,y)
        successor,_ = point(x,y)
        assert square*successor==divide(n[2],n[0])**2

        rows = evaluation(U,V)
        coefficients = line(list(zip(*rows[:4])))
        split_kernel(relation_matrix(coefficients+[zero,zero]),right=True)

        odd_kernel = kernel(rows[4:])
        assert len(odd_kernel)==2
        images = [[dot(row[:2],q[:2])+square*dot(row[2:],q[2:]) for row in rows[:4]]
                  for q in odd_kernel]
        assert len(kernel(images))==3
        common_value = next(row for row in images if any(row))+[zero,zero]
        coefficients = [dot(row,common_value) for row in zip(*gram_rows)]
        split_kernel(relation_matrix(coefficients),right=False)


def check_family(a,c,base,transform=None,fiber=None):
    u,v = sp.symbols("u v")
    checks = Specialization(base,fiber)
    r = relations(sp.Integer(1),a,c)
    if transform is None:
        transform = sp.eye(4)
    assert transform.det() and transform[:2,2:]==sp.zeros(2) and transform[2:,:2]==sp.zeros(2)
    rel = [transform*r[:,j].reshape(4,4)*transform.T for j in range(6)]
    even = sp.Matrix.vstack(*(sp.Matrix([[1,u,1,v]])*m for m in rel[:4]))
    matrix = DomainMatrix.from_Matrix(even)
    det = sp.cancel(matrix.domain.to_sympy(matrix.det()))
    checks.defined(det)
    gram = sp.diag(r[[0,1,4,5],:4].inv(),sp.Matrix([[0,1],[-1,0]]))
    for value in list(r)+list(gram):
        checks.defined(value)
    X,Y,Z,W = list(sp.Matrix([[1,u,1,v]])*transform)
    for condition in [2*Y*Y-X*X,c*(W*W+Z*Z)-6*a*W*Z]:
        check_component(rel,gram,a,c,transform,condition,sp.fraction(det)[0],checks)
    return checks.factors


def verify():
    a = (t*t+6)/(2*(t*t-6))
    c = 6*t/(t*t-6)
    assert sp.cancel(c*c-3*(2*a*a-sp.Rational(1,2)))==0
    factors = check_family(a,c,sp.QQ.frac_field(t))
    # c and -c give isomorphic presentations. Take the intersection of
    # the two exceptional supports and project along (2a-1)t^2=6(2a+1).
    A = sp.Symbol("A")
    exceptional = {2*A-1}  # missing t=infinity
    for f in factors:
        if any(sp.rem(g.subs(t,-t),f,t)==0 for g in factors):
            res = sp.resultant(f,(2*A-1)*t*t-6*(2*A+1),t)
            exceptional.update(pol for pol,_ in sp.factor_list(res)[1])
    assert exceptional=={2*A-1,2*A+1,2*A*A-1,2*A*A+1,4*A*A+1,4*A*A+3,A,A-1,A+1}
    transform = sp.diag(sp.Matrix([[1,2],[1,3]]),sp.Matrix([[1,1],[2,3]]))
    check_family(a,c,sp.QQ.frac_field(t),transform, t**4-6*t*t+36)
    check_family(t,3*t,sp.QQ.frac_field(t),transform,2*t*t+1)
    for sign in (1,-1):
        check_family(sp.Rational(sign,2),sp.S.Zero,sp.QQ,transform)
    check_family(sp.Rational(5,2),sp.Integer(6),sp.QQ)
    print("PASS kappa=1: generic locus, 4a^2=-3, 2a^2=-1, a=+/-1/2 and a=5/2; point, intersection and right-kernel identities")


if __name__=='__main__':
    verify()
