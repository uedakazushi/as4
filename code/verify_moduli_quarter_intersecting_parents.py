"""Separate the two U111 parents by an exact rational arc over Q(i)."""
from functools import cache
from itertools import combinations, product

import sympy as sp
from sympy.polys.rings import ring

from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_quarter_transverse_parents import pfaffians, transverse_graph
from verify_moduli_scalar_sections import cyclic_basis
from verify_scalar_quarter_u111_positive_koszul import four_tensor

FIELD = sp.QQ_I
DEGREE = 5


def marked_sample():
    # The old variable t is a*W, not the fourth letter of the adapted basis.
    values = (4*(1-sp.I),sp.I,2,6)
    def evaluate(polynomial):
        return sp.expand(sum(sp.Rational(str(c))*sp.prod(v**n for v,n in zip(values,powers))
                             for powers,c in polynomial.to_dict().items()))
    matrix = sp.Matrix([[evaluate(p) for p in row] for row in four_tensor()])
    top = matrix.to_DM().convert_to(FIELD)
    pivots = list(top.rref()[1])
    assert len(pivots)==6 and theta_ranks(top.extract(list(range(16)),pivots))==(44,42)
    return matrix


def pencil():
    """A frame over the e-local ring with twenty actual necklace coordinates."""
    e = sp.Symbol('e')
    words = list(product(range(4),repeat=4))
    basis = cyclic_basis(sp.I)
    matrices = [sp.Matrix([orbit.get(w,0) for w in words]).reshape(16,16) for orbit in basis]
    v = sp.eye(16)
    relations = sp.Matrix.hstack(v[:,0],v[:,10],v[:,1]-sp.I*v[:,4],
                                 v[:,9]-sp.I*v[:,6]+e*(v[:,11]-sp.I*v[:,14]))
    equations = sp.Matrix.hstack(*[(m*relations).reshape(64,1) for m in matrices])
    assert equations.subs(e,0).to_DM().convert_to(FIELD).rank()==40
    field = FIELD.frac_field(e)
    rows = equations.to_DM().convert_to(field).nullspace().to_Matrix()
    def primitive(row):
        lcm = sp.lcm([sp.denom(x) for x in row])
        integral = [sp.cancel(x*lcm) for x in row]
        divisor = sp.gcd_list(integral)
        return [sp.cancel(x/divisor) for x in integral]
    rows = sp.Matrix([primitive(row) for row in rows.tolist()])
    free = list(rows.subs(e,0).rref()[1])
    assert len(free)==20
    rows = (rows[:,free].inv()*rows).applyfunc(sp.cancel)
    a = sp.symbols('a:20')
    m = sum((p*b for p,b in zip(rows.T*sp.Matrix(a),matrices)),sp.zeros(16))
    sample = marked_sample()
    central = [sample[4*i+j,4*k+l] for i,j,k,l in (min(basis[c]) for c in free)]
    assert (m.subs(dict(zip(a,central))|{e:0})-sample).applyfunc(sp.expand).is_zero_matrix
    return m,a,e,central


def lift(m,a,e,central):
    """Fix the nine nonpivot coordinates and match all fifteen equations by degree."""
    principal = (1,2,3,5,8,12)
    rest = (6,7,11,13,14,15)
    pf = pfaffians(m)
    point = dict(zip(a,central))|{e:0}
    assert sp.expand(pf(principal).subs(point))!=0
    equations = sp.Matrix([pf(principal+pair) for pair in combinations(rest,2)])
    jac = equations.jacobian(a).subs(point).applyfunc(sp.expand).to_DM().convert_to(FIELD)
    cols,rows = list(jac.rref()[1]),list(jac.transpose().rref()[1])
    assert len(cols)==11
    inverse = jac.extract(rows,cols).inv()
    deriv = jac.extract(list(range(15)),cols)
    terms = [[(powers,FIELD.from_sympy(c)) for powers,c in sp.Poly(f,*a,e,domain=FIELD).terms()]
             for f in equations]
    series = [[FIELD.from_sympy(v)] for v in central]
    for degree in range(1,DEGREE+1):
        for v in series:
            v.append(FIELD.zero)
        @cache
        def monomial(powers):
            j = next((j for j,power in enumerate(powers) if power),None)
            if j is None:
                return [FIELD.one]+[FIELD.zero]*degree
            smaller = list(powers)
            smaller[j] -= 1
            prev = monomial(tuple(smaller))
            return [sum((prev[k]*series[j][d-k] for k in range(d+1)),FIELD.zero)
                    for d in range(degree+1)]
        errors = [sum((c*monomial(p[:-1])[degree-p[-1]] for p,c in row if p[-1]<=degree),FIELD.zero)
                  for row in terms]
        rhs = sp.Matrix([FIELD.to_sympy(-v) for v in errors]).to_DM().convert_to(FIELD)
        solution = inverse*rhs.extract(rows,[0])
        assert deriv*solution==rhs
        for j,value in zip(cols,solution.to_list_flat()):
            series[j][-1] = value
    return series


def substitute(polynomial,variables,values,r):
    result = r.zero
    for powers,c in sp.Poly(polynomial,*variables,domain=FIELD).terms():
        term = r(FIELD.from_sympy(c))
        for power,value in zip(powers,values):
            if power:
                term *= value**power
        result += term
    return result


def certify():
    m,a,e,central = pencil()
    series = lift(m,a,e,central)
    r,d = ring('d',FIELD)
    jets = [sum((r(c)*d**j for j,c in enumerate(row)),r.zero) for row in series]
    h = sp.eye(4)
    h[:,3] = h[:,1]+e*h[:,3]
    square = sp.kronecker_product(h,h)
    transformed = square.T*m*square
    _,b,coords,graph = transverse_graph()
    values = [substitute(transformed[i,j]/c,(*a,e),[*jets,d],r) for i,j,c in coords]
    def order(p):
        return min(powers[0] for powers in p)
    assert all(order(values[j])==1 for j in (1,2,3,8))
    for j,formula in graph.items():
        num,den = sp.fraction(sp.cancel(formula))
        denominator = substitute(den,b,values,r)
        defect = denominator*values[j]-substitute(num,b,values,r)
        assert denominator and (not defect or order(defect)>=order(denominator)+5)
    print('PASS U111: rank 42, five exact jet steps, all Laurent corrections vanish modulo e^5')


if __name__=='__main__':
    certify()
