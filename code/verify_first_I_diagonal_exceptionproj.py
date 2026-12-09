"""Certify the three directional resultants of the adopted parent pair are nonzero."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'certificates/first_I_diagonal_qplus_closed_H_primitive_w_linear_necessary_global_parent_V_open_rational_original_n_graph_exact_A_V_closed_exception_bounded.json.gz'
CERTIFICATE = ROOT / 'certificates/first_I_diagonal_exceptionproj.json'
NAMES = ('u', 'y', 'p', 'k')
POINT = (3, 5, 7)
ZERO = (0, 0)
ONE = (1, 0)


def multiply(left, right):
    a, b = left
    c, d = right
    return (a*c + b*d, a*d + b*c - 2*b*d)


def subtract(left, right):
    return (left[0]-right[0], left[1]-right[1])


def exact_divide(value, divisor):
    a, b = divisor
    conjugate = (a-2*b, -b)
    norm, check = multiply(divisor, conjugate)
    assert check == 0 and norm
    c, d = multiply(value, conjugate)
    assert c % norm == d % norm == 0
    return (c // norm, d // norm)


def parse(text):
    # The pinned parent polynomials use only integral coefficients.
    result = {}
    for term in text.replace(' - ', ' + -').split(' + '):
        exponents = [0]*4
        coefficient = -1 if term.startswith('-') else 1
        for factor in term.removeprefix('-').split('*'):
            base, _, power = factor.partition('^')
            if base in NAMES:
                index = NAMES.index(base)
                assert exponents[index] == 0
                exponents[index] = int(power or '1')
            else:
                assert not power
                coefficient *= int(base)
        key = tuple(exponents)
        assert key not in result and coefficient and key[-1] <= 1
        result[key] = coefficient
    return result


def specialize(poly, axis):
    degree = max(term[axis] for term in poly)
    values = [[0, 0] for _ in range(degree+1)]
    for term, coefficient in poly.items():
        for index, point in enumerate(POINT):
            if index != axis:
                coefficient *= point**term[index]
        values[term[axis]][term[-1]] += coefficient
    assert any(values[-1])
    return list(map(tuple, reversed(values)))


def sylvester(f, g):
    m, n = len(f)-1, len(g)-1
    return [[ZERO]*i + f + [ZERO]*(n-1-i) for i in range(n)] + [
        [ZERO]*i + g + [ZERO]*(m-1-i) for i in range(m)]


def determinant(matrix):
    # Fraction-free elimination over Z[k], k^2=1-2k.
    size = len(matrix)
    previous = ONE
    sign = 1
    for i in range(size-1):
        row = next(j for j in range(i, size) if matrix[j][i] != ZERO)
        if row != i:
            matrix[i], matrix[row] = matrix[row], matrix[i]
            sign *= -1
        pivot = matrix[i][i]
        for j in range(i+1, size):
            for h in range(i+1, size):
                entry = subtract(multiply(matrix[j][h], pivot),
                                 multiply(matrix[j][i], matrix[i][h]))
                matrix[j][h] = exact_divide(entry, previous)
        previous = pivot
    return multiply((sign, 0), matrix[-1][-1])


def compute():
    raw = SOURCE.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == 'd63b426d12b879378bd29c61cf855f09c5b36150ea5a6406ea01134cc6837d36'
    source = json.loads(gzip.decompress(raw))
    parent = source['fresh_whole_linear_actual_unit_content_and_parent_A_V_polynomials']
    polys = [parse(parent[key]) for key in (
        'actual_parent_constant_parent_unit_quotient_A',
        'actual_parent_linear_coefficient_V')]
    degrees = [max(sum(term[:3]) for term in poly) for poly in polys]
    assert degrees == [17, 16]
    resultants = []
    for axis in range(3):
        f, g = (specialize(poly, axis) for poly in polys)
        det = determinant(sylvester(f, g))
        assert det != ZERO
        resultants.append({'axis': NAMES[axis], 'degrees': [len(f)-1, len(g)-1],
                           'resultant_in_basis_1_k': list(det)})
    return {'source_sha256': digest, 'field_relation': 'k^2 + 2*k - 1',
            'fixed_coordinates_u_y_p_except_axis': list(POINT),
            'total_degrees_A_V': degrees, 'specialized_resultants': resultants}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    certificate = compute()
    if args.generate:
        with CERTIFICATE.open('x') as output:
            json.dump(certificate, output, indent=2)
            output.write('\n')
    else:
        assert certificate == json.loads(CERTIFICATE.read_text())
    print('PASS exact characteristic-zero directional resultants for A,V')
