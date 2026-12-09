"""Native all-ratio exclusion of r_z=r on the transverse phase graph."""
import gzip
import json

from flint import fmpq_mpoly_ctx

from verify_first_I_diagonal_direct280_r_one_commuting_empty import ROOT
from verify_first_I_diagonal_direct285_r_one_all_ratios_empty import replay
from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_unrestricted_phase_scale_unit import components, primitive_on_open

PARENT = fmpq_mpoly_ctx.get(("n","s","r","ell","k"))
INVARIANT = fmpq_mpoly_ctx.get(("m","h","a","w","k"))
CERT = ROOT / "certificates/first_I_unrestricted_distinct_nil_coordinates.json.gz"


def coefficients(row):
    """At d=1, Z=r, collect the constant and linear Y coefficient."""
    groups = [{},{}]
    for (i,j,a,b,d,z,y,k), value in row.to_dict().items():
        assert y in (0,1)
        monomial = (i,j,a+z,b,k)
        groups[y][monomial] = groups[y].get(monomial, 0) + value
    return [PARENT.from_dict(group) for group in groups]


def distinct_primitives(polys, units):
    result = []
    for poly in polys:
        value = primitive_on_open(poly, units)
        if value and value not in result:
            result.append(value)
    return result


def invariant_rows():
    rows, _ = original_data()
    n,s,r,ell,k = PARENT.gens()
    E = (s-r)*(n*r-r*r-r-1)+r*(s-1)*ell
    units = [s,s-1,s+1,r,r-1,s-r,s*r-1,k,k-1,k+1,k*k+2*k-1,
             n,n-1,n+1,n-3,E]
    pairs = [coefficients(row) for row in rows]
    b0,a0 = pairs[10]
    assert a0 and primitive_on_open(a0, units).is_constant()
    native = distinct_primitives((a0*b-b0*a for b,a in pairs), units)
    n,h,a,b,k = INVARIANT.gens()
    common = [h,1-h,a*a-h,a-1,a+1,k,k-1,k+1,k*k+2*k-1]
    even,odd = components(E,INVARIANT)
    e_norm = even**2-h*odd**2
    units = common+[n,n-1,n+1,n-3,e_norm]
    return distinct_primitives((part for p in native for part in components(p,INVARIANT)), units), common, e_norm


def normalize_trace(poly):
    """n=N/q, previous invariant parent coordinate becomes m times b."""
    m,h,a,b,k = INVARIANT.gens()
    q = a*a-h
    N = 3*q+4*h*(m+1)
    degree = poly.degrees()[0]
    groups = {}
    for (i,j,x,t,e),c in poly.to_dict().items():
        groups.setdefault((i,t),{})[(0,j,x,t,e)] = c
    return sum((INVARIANT.from_dict(g)*N**i*q**(degree-i)*m**t
                for (i,t),g in groups.items()),INVARIANT.constant(0))


def normalize_E(poly):
    """Replace b by 2h(w-a+1)/q, with q an AS unit."""
    m,h,a,w,k = INVARIANT.gens()
    q, numerator = a*a-h, 2*h*(w-a+1)
    degree = poly.degrees()[3]
    groups = {}
    for (i,j,x,t,e),c in poly.to_dict().items():
        groups.setdefault(t,{})[(i,j,x,0,e)] = c
    return sum((INVARIANT.from_dict(g)*numerator**t*q**(degree-t)
                for t,g in groups.items()),INVARIANT.constant(0))


def final_data():
    rows,common,e_norm = invariant_rows()
    m,h,a,w,k = INVARIANT.gens()
    q = a*a-h
    N = 3*q+4*h*(m+1)
    units = common+[m,m+1,N,N-q,N+q]
    e_factor = primitive_on_open(normalize_trace(e_norm),units)
    expected = (2*h*(a-1)+q*w)**2
    assert e_factor == expected / expected.leading_coefficient()
    mid = distinct_primitives(map(normalize_trace,rows),units+[e_factor])
    final_units = units+[w]
    return distinct_primitives(map(normalize_E,mid),final_units), final_units


def main():
    source, units = final_data()
    with gzip.open(CERT,"rt") as stream:
        data = json.load(stream)
    result,counts = replay(data,INVARIANT,units,source)
    assert result in (INVARIANT.constant(1), INVARIANT.constant(-1))
    assert dict(counts) == {"source":18,"combine":287,"multiply":118,"divide":260}
    print("PASS. r and r_z are distinct for every ordinary genuine parent (683 exact rational steps).")


if __name__ == "__main__":
    main()
