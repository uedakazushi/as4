"""Bound the first intrinsic ratio on every fixed pair of projective parent planes."""
import resource
import signal
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_diagonal_direct284_all_commuting_empty import BASE, OLD, physical
from verify_first_I_unrestricted_double_parent_E_empty import ROOT, original, replay
from verify_first_I_unrestricted_final_phase_rank import k as intrinsic


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    raw = original()['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']['all15_literal_original_Q_in_physical_unit_phase']
    assert [row['owner'] for row in raw] == list(range(15))
    rows = [{tuple(m):fmpq_mpoly(v,OLD) for m,v in row['actual_x0_x1_x2_b_quadric']} for row in raw]
    mons = sorted(set().union(*(set(row) for row in rows)))
    assert all(sum(m)==2 and m[2] <= 1 for m in mons)
    R = fmpq_mpoly_ctx.get(('n','s','r','ell','z'))
    n,s,r,ell,z = R.gens()
    E = (s-r)*(n*r-r*r-r-1)+r*(s-1)*ell
    gates = (s,r,s-1,s+1,n,n-1,n+1,n-3,E)
    _,s0,r0,_ = BASE.gens()
    fixed = (s0+r0,s0*s0-1,BASE.constant(1),2*(1-s0*s0))
    equations = []
    for i,row in enumerate(rows):
        # Denominator-cleared x0,x1,b all have k-degree <=2; b contains k²-1.
        for ydegree in (0,1):
            powers = []
            for m,f in row.items():
                if m[2] != ydegree:
                    continue
                valuations = []
                for unit in (intrinsic-1,intrinsic+1):
                    h = f
                    v = m[3]
                    while not h%unit:
                        h //= unit
                        v += 1
                    valuations.append(v)
                powers.append((int(f.degrees()[4])+2*(2-ydegree),*valuations))
            degree = max(t[0] for t in powers)
            cuts = [min(t[j] for t in powers) for j in (1,2)]
            expected = [(10,2,2),(7,2,2)] if i!=10 else [(7,1,1),(4,1,1)]
            assert (degree,*cuts) == expected[ydegree]
        polynomials = physical([row.get(m,OLD.constant(0)) for m in mons])
        eq = R.constant(0)
        for m,q in zip(mons,polynomials):
            q *= prod(v**a for a,v in zip(m,fixed))
            eq += R.from_dict({h+(m[2],):c for h,c in q.to_dict().items()})
        if eq.is_zero():
            assert i==10
            continue
        for gate in gates:
            while not eq%gate:
                eq //= gate
        equations.append(eq/eq.leading_coefficient())
    assert len(equations) == 14
    path = ROOT/'certificates/first_I_unrestricted_fixed_joint_planes_finite.json.gz'
    pin = '0c31d6ad5e7175b0dd055a17cc657f6baeec6480aeee40fdcdc00830f91e5ba9'
    counts = {'multiply':157,'combine':154,'divide':105,'source':14}
    assert replay(path,pin,equations,gates,counts,115) == -R.constant(1)
    print('PASS. All fixed pairs of nil parent planes allow at most nine marked ratios, including every closed base point.')


if __name__ == '__main__':
    verify()
