"""Exclude the zero of the global phase scale by exact native identities."""
from functools import cache
import gzip
import json

from flint import fmpq_mpoly_ctx

from verify_first_I_diagonal_direct280_r_one_commuting_empty import ROOT
from verify_first_I_diagonal_direct285_r_one_all_ratios_empty import replay
from verify_first_I_diagonal_direct290_global_phase_graph import original_data

PARENT = fmpq_mpoly_ctx.get(("d", "s", "r", "ell", "k"))
COVER = fmpq_mpoly_ctx.get(("d", "tau", "a", "L", "k"))
BASE = fmpq_mpoly_ctx.get(("d", "h", "a", "L", "k"))
CERT = ROOT / "certificates/first_I_unrestricted_phase_scale_unit.json.gz"


def primitive_on_open(poly, units):
    if not poly:
        return poly
    for unit in units:
        while not poly % unit:
            poly //= unit
    return poly / poly.leading_coefficient()


def native_coefficients(poly):
    """Substitute Z=rd, n=(r²+r+1)/r, clearing a common denominator in Y."""
    d, s, r, ell, k = PARENT.gens()
    n_degree = poly.degrees()[0]
    groups = {}
    for (i, j, a, b, h, z, y, e), coeff in poly.to_dict().items():
        assert y in (0, 1)
        summand = groups.setdefault((i, y), {})
        term = (h+z, j, a+z, b, e)
        summand[term] = summand.get(term, 0) + coeff
    result = [PARENT.constant(0), PARENT.constant(0)]
    for (i, y), terms in groups.items():
        result[y] += PARENT.from_dict(terms) * (r*r+r+1)**i * r**(n_degree-i)
    return result


def restricted_source(rows):
    d, s, r, ell, k = PARENT.gens()
    units = [s,s-1,s+1,r,r-1,s-r,s*r-1,k,k-1,k+1,k*k+2*k-1,
             d,ell,r+1,r*r+r+1,r*r+1]
    coeffs = [native_coefficients(row) for row in rows]
    constant, leading = coeffs[10]
    assert primitive_on_open(leading, units).is_constant() and leading
    result = []
    for b, a in coeffs:
        q = primitive_on_open(leading*b-a*constant, units)
        if q and q not in result:
            result.append(q)
    return result


@cache
def cover_powers(i, j, m, n):
    _, tau, a, _, _ = COVER.gens()
    return (1+tau)**i * (1-tau)**j * (a+tau)**m * (a-tau)**n


def components(poly, target=BASE):
    terms = poly.to_dict()
    s_degree = max(exp[1] for exp in terms)
    r_degree = max(exp[2]+exp[3] for exp in terms)
    groups = {}
    for (d,i,j,b,k), coeff in terms.items():
        groups.setdefault((i,j,b), {})[(d,0,0,b,k)] = coeff*2**b
    value = COVER.constant(0)
    for (i,j,b), group in groups.items():
        value += COVER.from_dict(group)*cover_powers(i,s_degree-i,j,r_degree-j-b)
    return [target.from_dict({(d,t//2,a,l,k): c for (d,t,a,l,k),c in value.to_dict().items()
                            if t%2 == parity}) for parity in (0,1)]


def main():
    rows, _ = original_data()
    d, h, a, ell, k = BASE.gens()
    units = [h,1-h,a*a-h,a-1,a+1,k,k-1,k+1,k*k+2*k-1,d,ell,a,3*a*a+h,a*a+h]
    source = []
    for row in restricted_source(rows):
        for part in components(row):
            normalized = primitive_on_open(part, units)
            if normalized and normalized not in source:
                source.append(normalized)
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    out, counts = replay(packet, BASE, units, source)
    assert out in (BASE.constant(1),BASE.constant(-1))
    assert dict(counts) == {"source":17,"combine":104,"multiply":31,"divide":128}
    print("PASS. The global phase scale T is nonzero at every ordinary physical AS point (280 exact steps).")


if __name__ == "__main__":
    main()
