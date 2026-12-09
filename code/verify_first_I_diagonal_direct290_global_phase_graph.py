"""Rebuild the six-coordinate phase graph from the original fifteen quadrics."""
import gzip
import json
from hashlib import sha256
from itertools import product

from flint import fmpq_mpoly, fmpq_mpoly_ctx

from verify_first_I_diagonal_direct280_r_one_commuting_empty import DIGEST, OLD, ORIGINAL, normalize
from verify_first_I_diagonal_direct285_r_one_all_ratios_empty import replay

PARENT = fmpq_mpoly_ctx.get(("n", "s", "r", "ell", "k"))
PHASE = fmpq_mpoly_ctx.get(("n", "s", "r", "ell", "d", "Z", "Y", "k"))
LINEAR = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def parent_units(ctx):
    n, s, r, ell, *_, k = ctx.gens()
    M = n*r-r*r-r-1
    E = (s-r)*M+r*(s-1)*ell
    return (n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,k,k-1,k+1,k*k+2*k-1,E)


def physical_row(row, mons):
    n, s, r, ell, k = PARENT.gens()
    zero, one = PARENT.constant(0), PARENT.constant(1)
    low = min(j-a-b for p in row for _,j,a,b,_ in p.to_dict())
    units = parent_units(PARENT)
    values = []
    for p in row:
        grouped = {}
        for (i,j,a,b,e), q in p.to_dict().items():
            shift = j-a-b-low
            assert shift >= 0 and not shift % 2
            grouped.setdefault(b, {})[(i,shift//2,a,0,e)] = q
        values.append(sum((PARENT.from_dict(v)*(ell-r-1)**b for b,v in grouped.items()), zero))
    values = normalize(values, units)
    # Dehomogenizing b=1 at the end preserves the nine distinct quadratic slots.
    degree = sum(mons[0])
    den = 2*(s*s-1)
    first = ((LINEAR[0],-one),(LINEAR[1],-s),(LINEAR[3],-s-r))
    second = ((LINEAR[1],one),(LINEAR[3],-one))
    out = {t: zero for t in mons}
    for t,v in zip(mons,values):
        for left in product(first,repeat=t[0]):
            for right in product(second,repeat=t[1]):
                dest = [0,0,t[2],t[3]]
                coeff = v*den**(degree-t[0])*2**(degree-t[1])
                for exp,scale in left+right:
                    dest = [a+b for a,b in zip(dest,exp)]
                    coeff *= scale
                out[tuple(dest)] += coeff
    out = normalize([out[t] for t in mons], units)
    return PHASE.from_dict({(i,j,a,b,*t[:3],e): q for p,t in zip(out,mons)
                            for (i,j,a,b,e),q in p.to_dict().items()})


def original_data():
    assert sha256(ORIGINAL.read_bytes()).hexdigest() == DIGEST
    with gzip.open(ORIGINAL, "rt") as stream:
        original = json.load(stream)
    rows = original["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]["all15_literal_original_Q_in_physical_unit_phase"]
    assert [r["owner"] for r in rows] == list(range(15))
    matrix = [{tuple(t): fmpq_mpoly(v, OLD) for t,v in row["actual_x0_x1_x2_b_quadric"]} for row in rows]
    mons = sorted(set().union(*(set(row) for row in matrix)))
    assert len(mons) == 9 and all(sum(t) == 2 and t[2] <= 1 for t in mons)
    gamma = original["fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units"]["actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b"]
    return [physical_row([row.get(t,OLD.constant(0)) for t in mons],mons) for row in matrix], physical_row([fmpq_mpoly(v,OLD) for v in gamma],LINEAR)


def check():
    rows,_ = original_data()
    n,s,r,ell,d,Z,Y,k = PHASE.gens()
    units = parent_units(PHASE)
    instructions = [
        ["source",3],["source",10],["source",12],["source",13],
        ["combine",[3,"-1"],[2,"1"]],["divide",4,7],["multiply",0,2],
        ["combine",[6,"6"],[5,"1"]],["divide",7,5],["divide",8,5],["divide",9,7],
        ["divide",10,11],["divide",11,12],["multiply",12,2],["combine",[1,"1"],[13,"1"]],
        ["divide",14,4],["divide",15,5],["divide",16,11]]
    end,_ = replay({"variables": list(PHASE.names()), "units": list(map(str,units)), "instructions": instructions}, PHASE,units,rows)
    M,V,c = n*r-r*r-r-1,r*(s-1),k*k-1
    E = (s-r)*M+V*ell
    Q,R = r*d-s*Z,r*d-Z
    a = c-2*k
    q = c*M*(d-Z)*(Q+V)+2*k*M*(r-s)*R+ell*R*(c*Q+a*V)
    assert end in (q,-q)
    assert V*q == c*(r-1)*M*Q*(Q+V)+E*R*(c*Q+a*V)
    assert rows[10].derivative(6) == c*(s+1)*(s*Z-r*d)*r**2*(s-1)**2
    assert all(row.degrees()[6] <= 1 for row in rows)
    print("PASS unrestricted six-coordinate phase graph: 18 exact steps, unit Y coefficient")


if __name__ == "__main__":
    check()
