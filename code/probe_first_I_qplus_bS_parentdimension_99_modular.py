"""Replay a finite-characteristic obstruction on the recorded 100 projected points."""
import gzip
import hashlib
import json
from flint import nmod_poly

import verify_first_I_qplus_bS_parentdimension_finite as finite


def probe():
    p, kv = finite.P, finite.K
    blob = (finite.base.ROOT/"research_inputs/first_I_qplus_bS_parentdimension_99_modular_WIP.json.gz").read_bytes()
    assert hashlib.sha256(blob).hexdigest() == "8943cafd0cfc1f1d6d010187ca6a9ebc3ed0f59053ba7211e9445e74db45f4ef"
    record = json.loads(gzip.decompress(blob))
    J = nmod_poly(record["r_monic"],p)
    S = nmod_poly(record["s_from_r"],p)
    R, one, zero = (nmod_poly(v,p) for v in ([0,1],[1],[]))
    assert J.gcd(J.derivative()) == 1 and J.degree() == 100
    sources = finite.coefficient_rows(finite.native_sources())
    factors = J.factor()[1]
    assert sorted(g.degree() for g,e in factors) == record["irreducible_degrees"]
    count = 0
    for g,e in factors:
        assert e == 1
        s = S % g
        r = R % g
        sp, rp = [one], [one]
        for _ in range(12):
            sp.append(sp[-1]*s % g)
            rp.append(rp[-1]*r % g)
        M = [[sum((int(c)*kv**h % p * sp[a]*rp[b] for (a,b,h),c in col.items()),zero) % g
              for col in row] for row in sources]
        pivots = []
        for j in range(10):
            i = len(pivots)
            h = next((h for h in range(i,11) if M[h][j]),None)
            if h is None:
                continue
            M[h],M[i] = M[i],M[h]
            inv = M[i][j].xgcd(g)[1] % g
            M[i] = [v*inv % g for v in M[i]]
            for h in range(11):
                if h!=i and M[h][j]:
                    scale = M[h][j]
                    M[h] = [(a-scale*b) % g for a,b in zip(M[h],M[i])]
            pivots.append(j)
        if r==1 and s==1:
            assert len(pivots) == 5
            continue
        assert all(t % g for t in (r,s,s-r,s-r*r,s-1,s+1,r-1,r+1,r*r+1,r*r+r+1))
        assert len(pivots) == 9
        free = next(j for j in range(10) if j not in pivots)
        v = [one]*10
        for i,j in enumerate(pivots):
            v[j] = -M[i][free] % g
        assert v[1] and (v[2]**2-v[1]*v[3]) % g
        count += g.degree()
    assert count == 99
    print("Observed 99 recorded nonboundary points failing the phase conic modulo 65537.")


if __name__=="__main__":
    probe()
