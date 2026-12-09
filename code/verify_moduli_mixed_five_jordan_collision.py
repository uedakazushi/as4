"""An algebraic arc from the balanced three-eigenvalue component to a Jordan chart."""
from itertools import combinations_with_replacement

import sympy as sp
from sympy.polys.puiseux import puiseux_ring
from sympy.polys.ring_series import rs_series_inversion, rs_trunc

from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    beta, cross, d, f, gamma, i, k, kernel, o, r, t, u, variables,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_rational_base import graph_evaluator
from verify_scalar_minus_zero_rank_five_mixed_quadratic_open_two_squares import (
    native_columns, v as jordan_v, w as jordan_w, z as jordan_z,
)

ring, parameter = puiseux_ring("x", sp.QQ_I)
CAP = 20


class Laurent:
    """A Gaussian Laurent polynomial modulo O(x^precision), with absolute precision."""
    def __init__(self, value=0, precision=CAP):
        if isinstance(value, Laurent):
            self.poly, self.prec = value.poly, value.prec
        else:
            if isinstance(value, float):
                value = sp.Rational(value)
            self.prec = min(precision, CAP)
            poly = value if isinstance(value, type(parameter)) else ring(value)
            self.poly = rs_trunc(poly, parameter, self.prec)

    def order(self):
        return min((exponent[0] for exponent in self.poly.monoms()), default=self.prec)

    def __add__(self, other):
        other = Laurent(other)
        return Laurent(self.poly + other.poly, min(self.prec, other.prec))

    __radd__ = __add__

    def __neg__(self):
        return Laurent(-self.poly, self.prec)

    def __sub__(self, other):
        return self + (-Laurent(other))

    def __rsub__(self, other):
        return Laurent(other) + (-self)

    def __mul__(self, other):
        other = Laurent(other)
        prec = min(self.prec + other.order(), other.prec + self.order())
        return Laurent(self.poly * other.poly, prec)

    __rmul__ = __mul__

    def inverse(self):
        assert self.poly
        prec = min(self.prec - 2*self.order(), CAP)
        return Laurent(rs_series_inversion(self.poly, parameter, prec), prec)

    def __pow__(self, power):
        if power < 0:
            return self.inverse()**(-power)
        if power == 0:
            return Laurent(1)
        square = self**(power//2)
        return square*square*self if power % 2 else square*square

    def __truediv__(self, other):
        return self * Laurent(other).inverse()

    def __rtruediv__(self, other):
        return Laurent(other) * self.inverse()

    def special(self):
        assert self.prec > 0 and self.order() >= 0
        return sp.QQ_I.to_sympy(self.poly.to_dict().get((0,), sp.QQ_I.zero))


def certify():
    x = Laurent(parameter)
    I = Laurent(sp.I)
    mixed = 1-91*I*x/20 + (-Laurent(8281)/800+455*I/36)*x**2
    square = Laurent(9)/100+819*I*x/4000
    n = -13*x/20
    scales = [91*I*x/40+8281*x**2/1600, 91*I*x/40-8281*x**2/1600, 3/(10*x), Laurent(1)]
    K = mixed+1
    eta = (x**2+1)*K/2-x**2*mixed*square
    denom = square*eta+2*(x-1)*(mixed*square-eta/x)/K-1-(x-1)**2/x
    time_squared = (x-1)**2/denom
    time = 80*I/(91*x)
    # Hensel for the unit x*t.  Each Newton step doubles the residual order.
    assert (x*x*(time*time-time_squared)).order() >= 1
    for _ in range(5):
        time = (time+time_squared/time)/2
    assert (x*x*(time*time-time_squared)).order() >= 12
    # Replace the computed iterate by the exact root modulo the certified precision.
    time = Laurent(time.poly, min(time.prec, (x*x*(time*time-time_squared)).order()-1))
    A = 2*x**2*mixed*(K*square-2)-(x**2+1)*(mixed-1)**2
    B = K*square-2
    C = (x**2+1)*(mixed-1)
    J, Jp = 2*x**2*mixed*B+C, 2*x**2*B-C
    assert (A.order(), B.order(), J.order(), Jp.order()) == (2, 0, 1, 1)
    H = (x-1)**2/(4*time**2)
    linear = 8*K*(x*x+1)*H/(x*x-1)

    def residual(s):
        return A*(n*n+H)-2*B*s*s+linear*s

    sigma = -65*x*x/128
    # F(x^2*y)/x^4 has a simple root at y=-65/128.
    assert residual(sigma).order() >= 5
    assert ((linear-4*B*sigma)/x**2).special() == sp.Rational(1183, 800)
    for _ in range(5):
        sigma -= residual(sigma)/(linear-4*B*sigma)
    assert residual(sigma).order() >= 12
    sigma = Laurent(sigma.poly, min(sigma.prec, residual(sigma).order()-2))
    self_pair = K/time
    bp, bq = time*time*square/K, time*time*eta/K
    dv, iv = n+Laurent(1)/2, sigma+eta/2
    names, evaluate = graph_evaluator()
    coeff = {name:time*val for name,val in zip(names, evaluate(x,mixed,square,dv,iv))}
    coeff.update({d:time*dv, i:time*iv, f:Laurent(1), k:mixed, o:Laurent(1),
                  r:Laurent(1), t:time, u:self_pair, beta:bp, gamma:bq})
    gram = [[Laurent(0) for _ in range(6)] for _ in range(6)]
    for symbol,(a,b) in zip(variables, combinations_with_replacement(range(6),2)):
        value = coeff.get(symbol)
        if value is None:
            value = Laurent(1)
            for factor in sp.Mul.make_args(kernel[symbol]):
                value *= coeff[factor]
        gram[a][b] = gram[b][a] = value

    # Columns of the basis change from the normalized eigenvariables to x,y,p,q.
    eigen = [[1,1,0,1],[I*x,-I*x,0,0],[0,0,0,x],[0,0,1,0]]
    matrix = [[val/scale for val,scale in zip(row,scales)] for row in eigen]
    det = 2*I*x*x/(scales[0]*scales[1]*scales[2])
    pairs = list(combinations_with_replacement(range(4),2))
    projected = []
    for a,b in pairs:
        row, col = matrix[a], matrix[b]
        forms = [row[j]*col[h]+row[h]*col[j] for j,h in [*cross,(2,3),(0,1)]]
        forms[-1] += bp*row[2]*col[2]+bq*row[3]*col[3]
        projected.append(forms)
    def dot(a,b):
        return sum((x*y for x,y in zip(a,b)), Laurent(0))
    products = [[dot(g,form) for g in gram] for form in projected]
    even = sp.Matrix([[ (dot(left,right)/det).special() for right in products]
                      for left in projected])

    # Recover the Jordan symmetric coefficient matrix from its six independent columns.
    source = native_columns().subs({jordan_z:2,jordan_v:3,jordan_w:5})
    sym = sp.Matrix(10,6,lambda a,b:
        (source[4*pairs[a][0]+pairs[a][1],b]+source[4*pairs[a][1]+pairs[a][0],b])/2)
    ids = [pairs.index(pair) for pair in [(0,0),(0,1),(0,3),(1,3),(2,3),(1,1)]]
    original_forms = sp.zeros(10,6)
    for j,row in enumerate(ids):
        original_forms[row,j] = 1
    original_forms[pairs.index((2,2)),5] = original_forms[pairs.index((3,3)),5] = 1
    assert even == original_forms*sym[ids,:]*original_forms.T
    # The odd operator is independent of the diagonal factors.
    X = sp.Symbol("X")
    eigen = sp.Matrix([[1,1,0,1],[sp.I*X,-sp.I*X,0,0],[0,0,0,X],[0,0,1,0]])
    operator = sp.zeros(4)
    operator[0,2],operator[2,2],operator[3,3] = 1,X,1
    assert eigen*sp.diag(0,0,1,X) == operator*eigen
    assert sp.expand(eigen.det()) == 2*sp.I*X**2
    print("PASS: simple Hensel roots, all 100 even entries, and the odd operator")


if __name__ == "__main__":
    certify()
