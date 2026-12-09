"""First-form y=0 projective four-point cover, original Pfaffian and its norms."""
from functools import cache, reduce
from itertools import combinations, combinations_with_replacement

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from first_I_reflected_regular_points import archive

FAMILY = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'
C = fmpq_mpoly_ctx.get(('h', 't', 'S', 'F', 'W'))
h, t, S, F, W = C.gens()
R = fmpq_mpoly_ctx.get(('lambda', 'T', 'm'))
lam, T, m = R.gens()
ZERO, ONE = R.constant(0), R.constant(1)
UNITS = (lam, T, lam - 1, lam - 4, 2*lam + 1, T - 4)


def strip(poly):
    for unit in UNITS:
        while poly and not poly % unit:
            poly //= unit
    return poly / poly.leading_coefficient() if poly else poly


def original_frame(family):
    # Pull back h^4 times a source under y=0, x=(1−h³)/h.
    # On a linear affine numerator the missing coordinate is W.
    old = fmpq_mpoly_ctx.get(('hh', 'x', 'y', 't', 'v4', 'v5'))

    @cache
    def pull(text, degree=0):
        out = C.constant(0)
        for (hh, x, y, tt, a, b), value in fmpq_mpoly(text, old).to_dict().items():
            if y:
                continue
            assert 4 + hh >= x and degree >= a + b
            out += value*h**(4+hh-x)*(1-h**3)**x*t**tt*S**a*F**b*W**(degree-a-b)
        return out

    scale = 4*h**5
    den = pull(family['auxiliary_denominator'])
    aux = [divmod(scale*pull(text, 1), den) for text in family['auxiliary_numerators']]
    assert all(not rem for _, rem in aux)
    u, g, j = [value for value, _ in aux]
    assert 2*h**3*u == scale*(4*h**4*S + 3*h**3*t*F + 3*h*S + h*W + t*F)
    v = [C.constant(0)]*12
    v[4], v[5], v[7], v[9], v[11] = scale*S, scale*F, g, j, scale*W
    v[1], v[3], v[6], v[8] = 2*h*(-2*h*v[4]-t*v[5]+u), -2*h*v[4]-2*u, t*v[5]-u, h*u
    for pivot, row in zip((0, 2, 10), family['linear_rows']):
        coeff = [pull(text) for text in row]
        numerator = -sum((a*b for a, b in zip(coeff, v)), C.constant(0))
        v[pivot], rem = divmod(numerator, coeff[pivot])
        assert not rem
    matrix = {}
    for indices, row in zip(combinations(range(12), 2), family['global_kernel_numerator']):
        if indices[1] < 6:
            matrix[indices] = sum((pull(text)*b for text, b in zip(row, v)), C.constant(0))

    @cache
    def pf(indices):
        if not indices:
            return C.constant(1)
        return sum(((-1)**(j+1)*matrix[indices[0], indices[j]]*pf(indices[1:j]+indices[j+1:])
                    for j in range(1, len(indices))), C.constant(0))
    factors = pf(tuple(range(6))).factor()[1]
    assert (h, 21) in factors and len(factors) == 3
    assert all(e == 1 for factor, e in factors if factor != h)
    return [factor for factor, _ in factors if factor != h]


def conic_coefficients(family):
    old = fmpq_mpoly_ctx.get(('v4', 'v5', 'hh', 'y', 't'))
    result = []
    for i, text in enumerate(family['quadrics']):
        bag = {}
        for (a, b, hh, y, tt), coeff in fmpq_mpoly(text, old).to_dict().items():
            if y:
                continue
            assert hh+b >= 2+i and (hh+b-2-i) % 3 == (tt+b) % 2 == 0
            bag.setdefault((a,b,2-a-b), {})[(int((hh+b-2-i)//3),int((tt+b)//2),0)] = 2*coeff
        result.append({key:R.from_dict(value) for key, value in bag.items()})
    return result


def compress_pfactor(factor):
    offset = min(hh+b for hh, _, _, b, _ in factor.monoms())
    bag = {}
    for (hh, tt, a, b, w), coeff in factor.to_dict().items():
        assert (hh+b-offset) % 3 == (tt+b) % 2 == 0
        bag.setdefault((a,b,w), {})[(int((hh+b-offset)//3),int((tt+b)//2),0)] = coeff
    return {key:R.from_dict(value) for key, value in bag.items()}


def determinant(matrix):
    if not matrix:
        return ONE
    matrix = [row[:] for row in matrix]
    denominator, sign = ONE, 1
    for i in range(len(matrix)-1):
        pivot = next((j for j in range(i,len(matrix)) if matrix[j][i]),None)
        if pivot is None:
            return ZERO
        if pivot != i:
            matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
            sign = -sign
        a = matrix[i][i]
        for j in range(i+1,len(matrix)):
            b = matrix[j][i]
            for k in range(i+1,len(matrix)):
                value, rem = divmod(a*matrix[j][k]-b*matrix[i][k],denominator)
                assert not rem
                matrix[j][k] = value
        denominator = a
    return sign*matrix[-1][-1]


def ternary_resultant(forms):
    # Macaulay's homogeneous resultant: quotient by the doubly divisible submatrix.
    degrees = [sum(next(iter(f))) for f in forms]
    degree = sum(d-1 for d in degrees)+1
    mons = [tuple(word.count(i) for i in range(3)) for word in combinations_with_replacement(range(3), degree)]
    redundant, matrix = [], []
    for j, mon in enumerate(mons):
        eligible = [i for i, d in enumerate(degrees) if mon[i] >= d]
        if len(eligible)>1:
            redundant.append(j)
        i = eligible[0]
        shift = [v-(degrees[i] if k == i else 0) for k, v in enumerate(mon)]
        matrix.append([forms[i].get(tuple(v-u for v,u in zip(target,shift)),ZERO) for target in mons])
    divisor = determinant([[matrix[i][j] for j in redundant] for i in redundant])
    assert divisor
    value, rem = divmod(determinant(matrix), divisor)
    assert not rem
    return value


def check():
    family = archive(FAMILY)
    q1, q2 = conic_coefficients(family)
    assert q1[(0,0,2)] == 1 and (0,0,2) not in q2 and q2[(0,1,1)] == 3*T*(T-4)*lam
    def entry(i,j):
        key = tuple(int(v==i)+int(v==j) for v in range(3))
        return (2 if i==j else 1)*(q1.get(key,ZERO)+m*q2.get(key,ZERO))
    pencil = determinant([[entry(i,j) for j in range(3)] for i in range(3)])
    coeff = [R.from_dict({(a,b,0):c for (a,b,k),c in pencil.to_dict().items() if k==i}) for i in range(4)]
    assert strip(coeff[0]) == lam+5
    exceptional = [strip(f).subs({0:-5}) for f in coeff[1:]]
    assert reduce(lambda a,b:a.gcd(b),exceptional).is_constant()
    disc = strip(pencil.discriminant(2))
    assert disc.degrees() == (4,4,0) and len(disc) == 18 and len(disc.factor()[1]) == 1
    factors = sorted(map(compress_pfactor,original_frame(family)),key=lambda f:sum(next(iter(f))))
    assert [sum(next(iter(f))) for f in factors] == [1,2]
    A = lam**2*T+lam*T**2-3*lam*T+1
    B = 3*lam**2*T-16*lam**2-lam*T**2+5*lam*T-8*lam-1
    for factor, expected in zip(factors,(A,A**3*B)):
        assert strip(ternary_resultant([q1,q2,factor])) == strip(expected)
    print('PASS y=0: four-point complete intersection, original projective frame, pencil discriminant (4,4), original Pfaffian norms A and A^3 B')


if __name__ == '__main__':
    check()
