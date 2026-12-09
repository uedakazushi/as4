"""Exclude the entire unrestricted fixed divisor ell=0 from the native parity equations."""
import gzip
import json
from pathlib import Path

from flint import fmpq_mpoly_ctx,fmpz

from first_I_direct290_phase_parity_rows import parity_rows
import verify_first_I_unrestricted_beta_fixed_kzero_empty as fixed

Q = fmpq_mpoly_ctx.get(("th","y","p","v","k"))
theta,y,p,v,k = Q.gens()
zero,one = Q.constant(0),Q.constant(1)
a,b = k*k-1,k*k-2*k-1
units = (theta,theta-1,theta-y*y,y-1,p,k,k-1,k+1,k*k+2*k-1,b,k-2,b*v-a,v-1)
certificate = Path(__file__).resolve().parents[1]/"certificates/first_I_unrestricted_fixed_divisor_empty.json.gz"


def normalized(q,gates):
    if not q:
        return q
    for g in gates:
        while not q%g:
            q //= g
    return q/q.leading_coefficient()


def on_divisor(row):
    # (L,P,X,W) = (p(y-1),-2/(y-1),(a-bv)/(a(v-1)),-2v/(y-1)).
    degree = row.degrees()
    groups = {}
    for (i,j,l,h,x,w,e),c in row.to_dict().items():
        group = groups.setdefault((l,h,x,w),{})
        group[(i,j,0,0,e)] = c
    q = zero
    for (l,h,x,w),coeffs in groups.items():
        q += (Q.from_dict(coeffs)*(p*(y-1))**l*(-2)**h*(y-1)**(degree[3]-h)*
              (a-b*v)**x*(a*(v-1))**(degree[4]-x)*(-2*v)**w*(y-1)**(degree[5]-w))
    return normalized(q,units)


def replay(rows,variables,gates,tape):
    history = []
    for op,*args in tape:
        if op=="source":
            i, = args
            assert 0<=i<len(rows)
            q = rows[i]
        elif op=="combine":
            q = zero
            for i,c in args:
                assert 0<=i<len(history)
                q += fmpz(c)*history[i]
        else:
            i,j = args
            assert 0<=i<len(history)
            if op=="multiply":
                assert 0<=j<len(variables)
                q = history[i]*variables[j]
            else:
                assert op=="divide" and 0<=j<len(gates)
                q,rem = divmod(history[i],gates[j])
                assert not rem
        assert q
        history.append(fixed.inf.primitive(q))
    return history[-1]


def main():
    raw,_ = parity_rows()
    rows = []
    for q in raw:
        h = on_divisor(q)
        if h and h not in rows:
            rows.append(h)
    assert len(rows)==20
    with gzip.open(certificate,"rt") as stream:
        data = json.load(stream)
    assert data["source_sha256"]==fixed.inf.cubic.DIGEST
    assert len(data["open"])==798 and len(data["closed"])==471
    assert replay(rows,Q.gens(),units,data["open"])==y
    closed_units = []
    for g in units:
        h = normalized(g.subs({"y":0}),closed_units)
        assert h
        if not h.is_constant() and h not in closed_units:
            closed_units.append(h)
    reduced = [normalized(q.subs({"y":0}),closed_units) for q in rows]
    assert replay([q for q in reduced if q],(theta,p,v,k),closed_units,data["closed"])==-one
    print("PASS original unrestricted AS fixed divisor ell=0 is empty for every parent.")


if __name__=="__main__":
    main()
