"""Every U21 curve top is the first nonzero coefficient of a U111 principal top."""
import json
from itertools import product
from pathlib import Path

import sympy as sp
from flint import fmpq_mpoly_ctx

from scalar_quarter_fixed_projection_kernel import PAIRS, Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_moduli_nil22_retwists import theta_ranks
from verify_scalar_large_commutators import K as WEDGES
from verify_scalar_quarter_u111_positive_koszul import four_tensor


ROOT = Path(__file__).resolve().parents[1]
R = fmpq_mpoly_ctx.get(("n","i","z"))
n,i,z = R.gens()
ZERO, ONE = R.constant(0), R.constant(1)
WORDS = list(product(range(4),repeat=2))


def truncated(poly):
    """QQ(i)[z,n]/(n^8) with no inversion of a parameter."""
    return (poly % n**8) % (i*i+1)


def inverse(value):
    constant = value.to_dict()[(0,0,0)]
    assert constant and (value-constant) % n == ZERO
    result = ONE / constant
    for _ in range(3):
        result = truncated(result*(2-value*result))
    assert truncated(result*value) == ONE
    return result


def transformed_top():
    e = z*n
    h, L = 1-2*z*e, i*(1+2*n/3)
    X = truncated((3*h-L*L*(h**3+2))*inverse(truncated(1-L*L*h*h)))
    Yparam = truncated(inverse(h)+h*X-h*h)
    T = truncated(((1-i)*h*(X-h)-(1+i)*L*(h**3-h*h*X+2))/2)
    assert truncated(X+Yparam-6-8*e**2) % n**3 == ZERO
    assert truncated(X-Yparam-8*e**3*(z-z**3)) % n**4 == ZERO
    assert truncated(T*T+(i-1)*h*(X-h)*T-i*(2*h**4-3*h**3*X+h*h*X*X+3*h-X)) == ZERO
    def evaluate(q):
        return truncated(sum((c*truncated(T**a*i**b)*truncated(h**j)*truncated(X**k)
                              for (a,b,j,k),c in q.to_dict().items()),ZERO))
    top = [[evaluate(q) for q in row] for row in four_tensor()]
    # The adapted basis in four_tensor() is dual to Z-C0*a0, a0, W-C0*a0, c0-h*a0.
    C0 = truncated(-h*(X-h))
    a0, c0 = [ONE,e,ZERO,ZERO], [ONE,-e,ZERO,ZERO]
    Z, W = [-2,0,4*e*e,4*i*e*e], [-2,0,4*e*e,-4*i*e*e]
    letters = [[w-C0*a for w,a in zip(Z,a0)], a0,
               [w-C0*a for w,a in zip(W,a0)], [c-h*a for c,a in zip(c0,a0)]]
    change = [[truncated(letters[a][p]*letters[b][q]) for a,b in WORDS] for p,q in WORDS]
    def dot(a,b):
        return truncated(sum((x*y for x,y in zip(a,b) if x and y),ZERO))
    left = [[dot(a,b) for b in zip(*top)] for a in change]
    return [[dot(a,b) for b in change] for a in left]


def main():
    parameter = sp.Symbol("z")
    source = ROOT / "certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json"
    data = json.loads(source.read_text())["polynomial_kernel_column_3z_scaled"]
    middle = sp.zeros(12)
    for (j,k), word in zip(PAIRS,data,strict=True):
        middle[j,k] = sp.sympify(word)
        middle[k,j] = -middle[j,k]
    a,b,c,d = Y
    forms = [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+(parameter-parameter**3)*a*b+a*c]
    frame = sp.Matrix.hstack(*(tensor_quad(q) for q in forms), *(sp.I*w for w in WEDGES))
    target = frame*middle*frame.T
    multiplier = -512*(1+sp.I)*parameter**6/3
    for p,row in enumerate(transformed_top()):
        for q,entry in enumerate(row):
            assert all(power == 7 for power,_,_ in entry.to_dict())
            coefficient = sum(sp.Rational(str(value))*sp.I**b*parameter**c
                              for (_,b,c),value in entry.to_dict().items())
            assert sp.expand(coefficient-multiplier*target[p,q]) == 0
    sample = target.subs(parameter,1).applyfunc(sp.expand).to_DM().convert_to(sp.QQ_I)
    pivots = list(sample.rref()[1])
    assert theta_ranks(sample.extract(list(range(16)),pivots)) == (44,42)
    print("all 256 U21 top coefficients are the degree-seven leading terms of the U111 arc")


if __name__ == "__main__":
    main()
