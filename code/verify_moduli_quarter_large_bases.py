"""Grassmann limits for the planar four-point and length-three flag families."""
from itertools import combinations

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_finite_three_simple_full_flag_family import coordinates
from verify_moduli_nil22_retwists import theta_ranks


a, b, c, d = letters = sp.symbols("a b c d", commutative=False)
i = sp.I


def bracket(x, y):
    return x*y-y*x


def symmetric(x, y):
    return (x*y+y*x)/2


def columns(relations):
    expanded = [sp.expand(row) for row in relations]
    return sp.Matrix([[row.coeff(x*y) for row in expanded]
                      for x in letters for y in letters])


def planar(s):
    return [a*a-b*b, a*a-c*c, bracket(c, a+s*b)-i*d*d,
            d*a-i*a*d, d*b-i*b*d, d*c+i*c*d]


def planar_double():
    return [a*b-c*a-2*b*c-2*i*d*d, a*c-b*a-2*b*c-2*i*d*d,
            a*d+i*d*a, b*d-i*d*c, c*b+b*c, c*d-i*d*b]


def double_flag(u):
    return [bracket(a, b)+i*(u+1)*d*d, c*b+i*b*c,
            c*a-i*a*c-4*i*u*b*c+i*b*d-d*b,
            d*a+i*a*d+2*i*a*c+4*i*u*b*c-2*i*b*d,
            c*d+d*c+d*d, bracket(c, d)-2*i*b*b]


def double_zero():
    return [bracket(a, b)+i*d*d/2, c*b+i*b*c, c*a-i*a*c-2*i*b*c,
            d*a+i*a*d+2*i*a*c+2*i*b*c, c*d+d*c+d*d, bracket(c, d)-2*i*b*b]


def edge(u):
    return [bracket(a, b)-i*(u+1)/u*d*d, c*a-i*u*b*c, c*b-i/u*a*c,
            d*(b-a)+i*(b-a)*d-i*(a+u*b)*c,
            c*d+d*c-(1-u)/u*d*d, bracket(c, d)-i*(a*b+b*a)]


def edge_nil():
    return [a*b+b*a, c*a-i*b*c, c*b-i*a*c, d*(b-a)+i*(b-a)*d,
            d*d-i*a*b, c*d+d*c+d*d]


def lifted(n, p):
    D = (1-4*n)**2-8*n*p
    E = 1-6*n+8*n*n-4*n*p
    half = sp.Rational(1, 2)
    graph = sp.Matrix([
        [0, 0, 0, 0, (1-4*n+2*p)/(2*E), -1/E],
        [0, 0, (4*n-1)/(2*D), 2*n/D, 0, 0],
        [0, 0, -half, -half, 0, 0],
        [0, -D/2, 2*n, 2*n, 0, 0],
        [0, D/2, -(4*n-1)/2, -(4*n-1)/2, 0, 0],
        [n, 0, 0, 0, 0, 0],
    ]).applyfunc(sp.cancel)
    q = [symmetric(a, b), symmetric(a, c), symmetric(b, c)-symmetric(a, d),
         symmetric(b-a, d), symmetric(c, d), d*d]
    wedges = [bracket(x, y) for x, y in combinations(letters, 2)]
    return [q[j]+i*sum(wedges[k]*graph[k, j] for k in range(6)) for j in range(6)]


def substitute(relations, images):
    return [row.xreplace(dict(zip(letters, images))) for row in relations]


def check_limit(t, source, images, target):
    specialized = columns(target)
    pivots = list(specialized.T.rref()[1])
    assert len(pivots) == 6
    family = columns(substitute(source, images)).applyfunc(sp.cancel)
    # A Grassmannian chart shared by the special and generic points.
    generic_chart = family*family[pivots, :].inv()
    special_chart = specialized*specialized[pivots, :].inv()
    for x, y in zip(generic_chart, special_chart):
        assert sp.cancel(sp.cancel(x).subs(t, 0)-y) == 0


def wedge_kernel(frame):
    """Flatten the cyclic condition in the wedge square of the chosen columns."""
    pairs = list(combinations(range(frame.cols), 2))
    wedge = sp.Matrix.hstack(*[(frame[:,j]*frame[:,k].T-frame[:,k]*frame[:,j].T).reshape(256, 1)
                               for j, k in pairs])
    rotate = [(j % 64)*4+j//64 for j in range(256)]
    equations = (wedge+i*wedge[rotate, :]).applyfunc(sp.expand)
    kernel = equations.to_DM().convert_to(sp.QQ_I).nullspace().transpose().to_Matrix()
    pivot = list(kernel.T.rref()[1])
    return wedge, (kernel*kernel[pivot, :].inv()).applyfunc(sp.expand), pairs


def classified_point(quadrics, parameters):
    frame = columns(quadrics + [i*bracket(x, y) for x, y in combinations(letters, 2)])
    _, kernel, pairs = wedge_kernel(frame)
    assert kernel.cols == len(parameters)
    skew = sp.zeros(12)
    for (j, k), coefficient in zip(pairs, kernel*sp.Matrix(parameters)):
        skew[j,k], skew[k,j] = coefficient, -coefficient
    return (frame*skew[:, :6]).applyfunc(sp.expand)


def large_base_witnesses():
    uv = list(combinations(letters, 2))
    quadrics = [symmetric(x, y) for x, y in uv]
    half = sp.Rational(1, 2)
    n = sp.Integer(2)
    ten = [9*half, 4, -4, 1, 0, 2, 1, 1, 0, -half, 0, 2, 2, 0, 1, 2, 0, 1]
    two = [1, n-3*half/2, 1, 0, -3*half, 2*n-5*half/2, n-half/2, 1,
           1-2*n, -2*n*n+3*n-9*half/4, n/2-half/4, 2*n+half, -3*half,
           n, 4*n*n-5*n+5*half]
    qa, qb, qc = symmetric(a,b), symmetric(a,c), symmetric(b,c)
    p, q, r, f = sp.eye(4).columnspace()
    tensor = sp.kronecker_product
    examples = [
        (quadrics, ten, (p, q-4*r+9*half*f, q, p-half*r-2*f)),
        ([qa-d*d, qb-d*d, qc, symmetric(a,d), symmetric(b,d), symmetric(c,d)],
         two, (p, q+r-f, q, p-2*f/5)),
        ([qa, qb, qc, symmetric(b-a,d), symmetric(c-a,d), d*d],
         coordinates(sp.Integer(1)), (q, p+r+f, r, p+q-3*f/2)),
    ]
    for forms, parameters, basis in examples:
        relations = classified_point(forms, parameters)
        R = relations.T
        u,v,s,t = basis
        assert sp.Matrix.hstack(*basis).det() != 0
        for x,y in [(u,v),(s,t)]:
            assert (R*tensor(x,x)).applyfunc(sp.expand) == sp.zeros(6,1)
            assert (R*(tensor(x,y)-i*tensor(y,x))).applyfunc(sp.expand) == sp.zeros(6,1)
        words = ((u,s), (u,t), (s,u), (s,v), (u,v), (s,t))
        evaluated = R*sp.Matrix.hstack(*(tensor(x,y) for x,y in words))
        assert evaluated.to_DM().convert_to(sp.QQ_I).rank() == 6
        assert theta_ranks(relations.to_DM().convert_to(sp.QQ_I)) == (44,42)

    relations = columns(lifted(sp.Integer(2), sp.Integer(1)))
    assert theta_ranks(relations.to_DM().convert_to(sp.QQ_I)) == (44,42)
    wedge, kernel, _ = wedge_kernel(relations)
    assert kernel.cols == 1
    w = (wedge*kernel).reshape(16,16).applyfunc(sp.expand)
    sign = tensor(sp.diag(1,1,-1,-1), sp.diag(1,1,-1,-1))
    assert sign*w*sign == -w and w[:,0] == w[:,5] == sp.zeros(16,1)
    alternating = sp.Matrix([[w[1, j],w[4, 4+j]] for j in (2,3)])
    assert sp.expand(alternating.det()) != 0


def main():
    t, u, r = sp.symbols("t u r", nonzero=True)
    double_in_xyz = substitute(planar_double(), (a, (c+b)/2, (c-b)/2, d))
    check_limit(t, planar(-1+t*t), (b, b+t*t*a, c, 2*t*d), double_in_xyz)
    for rows in (planar(sp.Integer(2)), planar_double()):
        matrix = DomainMatrix.from_Matrix(columns(rows)).convert_to(sp.QQ_I)
        assert theta_ranks(matrix) == (44, 44)

    parameter = -2/r**2
    check_limit(t, lifted(t/2, (1-parameter)/(4*t)), (a, b, c/(t*r), r*d),
                edge(parameter))
    check_limit(t, edge(1+t), (a, b, i*t*c, i*d), edge_nil())
    n = -t/2
    D = -1+2*u*t
    check_limit(t, lifted(n, ((1-4*n)**2-D)/(8*n)), (b+t*a, b, c/t, -d),
                double_flag(u))
    check_limit(t, double_flag(1/(2*t)), (a/t, b, c, d), double_zero())
    large_base_witnesses()
    print("PASS: planar component, five Grassmann limits and four unique C/I witnesses")


if __name__ == "__main__":
    main()
