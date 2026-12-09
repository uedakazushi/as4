"""Classify the full projective boundary of the unrestricted beta phase equations."""
import gzip
import json
from hashlib import sha256
from math import gcd, lcm

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, fmpz

import verify_first_I_unrestricted_beta_phase_cubic as cubic

ROOT = cubic.ROOT
CERT = ROOT / "certificates/first_I_unrestricted_beta_phase_infinity.json.gz"
B = cubic.RING
n, s, r, h, k = B.gens()
R = fmpq_mpoly_ctx.get(("n", "s", "r", "h", "k", "X", "Y"))
N, S, P, H, K, X, Y = R.gens()


def clean(row):
    return cubic.primitive(row, cubic.PARENT_UNITS)


def matrix():
    assert sha256(cubic.SOURCE.read_bytes()).hexdigest() == cubic.DIGEST
    with gzip.open(cubic.SOURCE, "rt") as stream:
        frame = json.load(stream)["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    monomials = list(map(tuple, frame["actual_all_phase2_monomials"]))
    assert [monomials[j] for j in (6, 3, 8, 7, 4)] == [
        (1, 0, 1, 0), (0, 1, 1, 0), (2, 0, 0, 0), (1, 1, 0, 0), (0, 2, 0, 0)]
    rows = []
    for raw in frame["all15_literal_original_Q_in_physical_unit_phase"]:
        native = {tuple(e): q for e, q in raw["actual_x0_x1_x2_b_quadric"]}
        line = [fmpq_mpoly(native[e], cubic.NATIVE).to_dict() for e in monomials]
        floor = min(j-a-c for term in line for _, j, a, c, _ in term)
        assert all((j-a-c-floor) % 2 == 0 for term in line for _, j, a, c, _ in term)
        rows.append(clean([B.from_dict({(i,(j-a-c-floor)//2,a,c,l): value
                          for (i,j,a,c,l), value in term.items()}) for term in line]))
    return rows


def normalized_forms():
    rows = matrix()
    a, b, c, d, e = [rows[10][j] for j in (6,3,8,7,4)]
    assert clean([a])[0].is_constant()
    v0 = e*a*a-a*b*d+b*b*c
    result = []
    for i, row in enumerate(rows):
        a1, b1, c1, d1, e1 = [row[j] for j in (6,3,8,7,4)]
        last = a*b1-a1*b
        coeff = [a*c1-a1*c, a*(a*d1-2*b*c1)-a1*(a*d-2*b*c)-last*c,
                 a*(e1*a*a-d1*a*b+c1*b*b)-last*(a*d-2*b*c)-a1*v0, last]
        if i == 10:
            assert not any(coeff)
        else:
            result.append(clean(coeff))
    scales = []
    for column in zip(*result):
        factor = B.constant(0)
        for poly in column:
            factor = factor.gcd(poly)
        assert clean([factor])[0].is_constant()
        scales.append(factor)
    assert scales[0]*scales[2] == scales[1]**2
    condition = v0*scales[0]*scales[3]/(scales[1]*scales[2])
    assert condition == -s*(s-1)*(s*s+s*r*h+r**3)
    return [clean([z/div for z, div in zip(row,scales)]) for row in result]


def lift(poly):
    return R.from_dict({e+(0,0): c for e,c in poly.to_dict().items()})


def specialize_h(poly, degree):
    """Replace h by -(s^2+r^3)/(sr) with a common clearing degree."""
    result = B.constant(0)
    for (i,j,a,b,e), c in poly.to_dict().items():
        result += c*n**i*s**j*r**a*k**e*(-s*s-r**3)**b*(s*r)**(degree-b)
    return result


def exclude_zero_x(rows):
    paired = []
    for row in rows:
        degree = max(z.degrees()[3] for z in row[2:])
        paired.append(clean([specialize_h(z,degree) for z in row[2:]]))
    unit = n*s*r-s*s-s*r-r*r
    common = B.constant(0)
    for _, q in paired:
        common = common.gcd(q)
    assert common == (s-r)*unit

    def minor(i,j):
        a,b = paired[i]
        c,d = paired[j]
        return clean([a*d-b*c])[0]
    assert minor(1,3) == k*k*(s-r)**3*unit**3
    assert minor(3,4) == (s*s-r**3)*(s-r)**2*unit**2
    q = minor(0,4).compose(n,s**3,s**2,h,B.constant(0))
    assert 9*q == -s**18*(s-1)**5*(s*s+s+1)**2*(n*s-s*s-s-1)**3


def primitive(poly):
    coeffs = poly.coeffs()
    return poly*fmpq(lcm(*(int(c.q) for c in coeffs)),gcd(*(int(c.p) for c in coeffs)))


def verify_trace(tape, source):
    history = []
    units = [N,N-1,N+1,N-3,S,S-1,S+1,P,K-1,K+1,K*K+2*K-1,X]
    for op, *args in tape:
        if op == "source":
            i, = args
            assert 0 <= i < len(source)
            z = source[i]
        elif op == "combine":
            z = R.constant(0)
            for i, w in args:
                assert 0 <= i < len(history)
                z += fmpz(w)*history[i]
        else:
            i,j = args
            assert 0 <= i < len(history)
            if op == "multiply":
                assert 0 <= j < len(R.gens())
                z = history[i]*R.gens()[j]
            else:
                assert op == "divide" and 0 <= j < len(units)
                z, rem = divmod(history[i],units[j])
                assert not rem
        assert z
        history.append(primitive(z))
    return history[-1]/history[-1].leading_coefficient()


def parameterized_boundary(rows,a,nn,nd):
    """Check every row after h=a+r/a, X=s+ra, Y=s(s-1)(s+r²/a)."""
    x = s+r*a
    ynum = s*(s-1)*(s*a+r*r)
    for row in rows:
        dh = max(q.degrees()[3] for q in row)+1
        dn = max(q.degrees()[0] for q in row)
        answer = B.constant(0)
        for j, q in enumerate(row):
            scale = (x*x,x,B.constant(1),ynum)[j]
            for (i,b,c,l,e), value in q.to_dict().items():
                answer += value*scale*nn**i*nd**(dn-i)*(a*a+r)**l*a**(dh-l-int(j==3))*s**b*r**c*k**e
        assert not answer


def exclude_two_boundary_points():
    with gzip.open(cubic.SOURCE,"rt") as stream:
        packet = json.load(stream)["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]
    gamma = packet["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]
    assert len(gamma) == 4
    for text in gamma:
        terms = fmpq_mpoly(text,cubic.NATIVE).to_dict()
        floor = min(j-a-c for _,j,a,c,_ in terms)
        assert all((j-a-c-floor) % 2 == 0 for _,j,a,c,_ in terms)
        q = B.from_dict({(i,(j-a-c-floor)//2,a,c,l): value for (i,j,a,c,l),value in terms.items()})
        # Two moving roots, or one fixed and one moving root, respectively.
        assert not q.compose(n,s,B.constant(1),1-n,k)
        assert not cubic.clear(q.compose(n,s,r,-1-r,k),0,r*r+r+1)


def main():
    rows = normalized_forms()
    exclude_zero_x(rows)
    exclude_two_boundary_points()
    source = [X*Y-S*(S-1)*(S*S+S*P*H+P**3)]
    source.extend(sum((lift(z)*m for z,m in zip(row,(X*X,X,R.constant(1),Y))),R.constant(0)) for row in rows)
    with gzip.open(CERT,"rt") as stream:
        packet = json.load(stream)
    assert packet["source_sha256"] == cubic.DIGEST
    targets = [(X-S)**2-P*H*(X-S)+P**3,
               N*S*P-N*P*P-N*P*X+S*P*H-S+P**3-P*H*X-P*H+X]
    for tape, target in zip(packet["identities"],targets,strict=True):
        assert verify_trace(tape,source) == target/target.leading_coefficient()
    parameterized_boundary(rows,-B.constant(1),n,B.constant(1))
    parameterized_boundary(rows,h,h-h*h-1,h)
    print("PASS exact unrestricted phase boundary, two spectral divisors and length seven on the complement.")


if __name__ == "__main__":
    main()
