"""Three torus coordinates for the five necessary equations on the H=0 chart."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import resource
import signal

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_diagonal_qplus_closed_H_trace_e_special_unit_monic_three import CERT as W_BASE
from verify_first_I_diagonal_qplus_closed_H_quadbound import CERT as QUADRATIC
from verify_first_I_diagonal_qplus_closed_H_quadbound_phase_graph import CERT as PHASE

ROOT = Path(__file__).resolve().parents[1]
CERT = 'certificates/first_I_qplus_closed_h_three_coordinates.json'
SOURCE = fmpq_mpoly_ctx.get(('u', 'y', 'w', 'p', 'k'))
TARGET = fmpq_mpoly_ctx.get(('x', 'y', 'z', 'k'))
x, y, z, k = TARGET.gens()
f = k*k + 2*k - 1
E = y*y - 1
c = 8 - 20*k
A = (11*k - 5)*y + 3 - 5*k
B = 2 - 2*k


def red(poly):
    quotient, remainder = divmod(poly, f)
    assert quotient*f + remainder == poly
    assert len(poly) < 100000 and all(
        6*int(i) + 3*int(j) + 6*int(l) <= 100
        and max(int(v.denominator).bit_length(), abs(int(v.numerator)).bit_length()) < 40000
        for (i, j, l, _), v in poly.to_dict().items())
    return remainder


N = red(-A - B*x - c*(k+2)*z)


def primitive(poly):
    assert poly
    denominator = math.lcm(*(int(v.denominator) for v in poly.coeffs()))
    numerator = poly*denominator
    content = math.gcd(*(int(v) for v in numerator.coeffs()))
    result = numerator/content
    assert result*content == poly*denominator
    return result


def pullback(poly, c_power=None):
    # theta=E/x, w=Ez/x, p=N/(cz); clear the same units in every term.
    terms = poly.to_dict()
    d = max(i+l for i, j, l, m, h in terms)
    b = max(0, max(m-l for i, j, l, m, h in terms))
    if c_power is None:
        c_power = max(m for i, j, l, m, h in terms)
    out = TARGET.constant(0)
    for (i, j, l, m, h), scalar in terms.items():
        assert c_power >= m
        out += red(scalar*x**(d-i-l)*E**(i+l)*y**j*z**(b+l-m)
                   * red(N**m)*c**(c_power-m)*k**h)
    return red(out), [int(d), int(b), int(c_power)]


def build():
    base = {}
    pins = {}
    for name in (W_BASE, QUADRATIC, PHASE):
        blob = (ROOT/name).read_bytes()
        pins[name] = hashlib.sha256(blob).hexdigest()
        base[name] = json.loads(gzip.decompress(blob))
    chart = base[W_BASE]['fresh_genuine_w_two_way_original_graph_all_five_sources_and_units']
    assert red(c*(-20*(-2-k)+8)) == -16
    assert not pullback(fmpq_mpoly(base[PHASE]['global_phase_linear'], SOURCE))[0]
    required = ['y', 'u', 'w', '-y + 1', 'y + 1', 'u + y^2 - 1',
                'u + w', '-y^2 + w + 1']
    assert set(required) <= set(chart['actual_known_w_AS_unit_numerators'])
    # x+1,z+1,z-x are the images of (theta+E),
    # (theta+w), (w-E), respectively, divided by theta.
    units = [x, x+1, y-1, y+1, z, z+1, z-x]
    source = [base[QUADRATIC]['quadratic'], *chart['actual_five_w_phase_polynomials']]
    polys = []
    records = []
    for expr in source:
        raw, denominator = pullback(fmpq_mpoly(expr, SOURCE), c_power=3)
        image = primitive(raw)
        powers = []
        for unit in units:
            count = 0
            while not image % unit:
                quotient = image // unit
                assert quotient*unit == image
                image = quotient
                count += 1
            powers.append(count)
        image = primitive(image)
        polys.append(str(image))
        records.append({'denominator_powers_x_z_c': denominator, 'removed_unit_powers': powers,
                        'terms':len(image), 'total_degree_without_k':
                            max(int(i+j+l) for i,j,l,_ in image.to_dict())})
    assert [r['total_degree_without_k'] for r in records] == [5, 7, 6, 9, 10, 9]
    gates = chart['actual_known_w_AS_unit_numerators'] + ['7*u+k-3']
    assert base[W_BASE]['actual_7u_plus_k_minus_3_unit_on_entire_current_H0_AS_domain']
    return {'source_sha256':pins, 'variables':['x','y','z','k'],
            'phase_numerator': str(N), 'phase_denominator': str(c*z),
            'unit_factors':list(map(str,units)), 'transformation_records':records,
            'necessary_polynomials':polys, 'gates':{
                g:str(primitive(pullback(fmpq_mpoly(g,SOURCE))[0])) for g in gates}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generate', action='store_true')
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    result = build()
    if args.generate:
        with (ROOT/CERT).open('x') as out:
            json.dump(result, out, indent=2)
            out.write('\n')
    else:
        assert json.loads((ROOT/CERT).read_text()) == result
    print('PASS global H=0 three-coordinate graph and six necessary equations, degrees 5/7/6/9/10/9')
