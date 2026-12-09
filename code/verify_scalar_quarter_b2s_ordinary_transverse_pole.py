"""Exclude every ordinary transverse B2s pair with one marked direction at infinity."""
from itertools import combinations

from flint import fmpq_mpoly_ctx

import scalar_quarter_b2s_ordinary_transverse as m
from scalar_quarter_u111_ordinary_mark import pfaffians
from scalar_quarter_u111_positive_phase_graph import primitive


def kernel_directions():
    ring = fmpq_mpoly_ctx.get(('A','B')+tuple('v'+str(i) for i in range(12)))
    A,B,*v = ring.gens()
    z = ring.constant(0)
    C = [[sum((f.compose(A,B)*t for f,t in zip(col,v)),z) for col in row] for row in m.matrix()]
    def pair(i,j,mark):
        p,q = m.word(mark,i),m.word(mark,j)
        return sum(((p[l]*q[n]-p[n]*q[l]).compose(A,B)*C[l][n]*(int(n<6)-int(l>=6))
                    for l,n in combinations(range(12),2)),z)
    directions = [[pair(1,5-mark,mark),-pair(0,5-mark,mark),pair(0,1,mark)] for mark in (2,3)]
    assert directions==[[-2*v[1]+2*v[2]-2*v[8]-2*v[10]+2*v[11],-2*v[8],-2*v[7]],
                        [-2*v[11],2*v[10],B*(v[1]-v[2]+v[8]+v[10])-v[1]+v[2]-v[6]-2*v[7]]]


def verify():
    kernel_directions()
    fixed,pivots,initial = m.incidence(True)
    gates = m.gates
    rows,first = m.solve_row(initial,10,4,gates)
    rows,second = m.solve_row(rows,15,1,gates)
    rows,third = m.solve_row(rows,13,0,gates)
    assert [n for n,f in rows.items() if f]==[18,19]
    ring = fmpq_mpoly_ctx.get(('e','k','j','h','d'))
    e,k,j,h,d = ring.gens()
    o,z = ring.constant(1),ring.constant(0)
    for mode in ('k0','j0','open'):
        subs = [first,second,third]
        K,J = (z if mode=='k0' else k),(z if mode=='j0' else j)
        points = [(v,o) for v in (z,z,z,h,z,d,e,K,J)]
        subgates = [e,K-1,K+1,J-1,J+1]
        if mode=='k0':
            assert all(not f.compose(m.A,m.B,m.a,m.h,m.b,m.d,m.e,m.Z,m.j) for f in rows.values())
        elif mode=='j0':
            subgates.append(K)
            current = {n:f.compose(m.A,m.B,m.a,m.h,m.b,m.d,m.e,m.k,m.Z) for n,f in rows.items() if f}
            for lab,col in ((19,6),(18,3)):
                current,sol = m.solve_row(current,lab,col,gates+(m.k,))
                subs.append(sol)
            assert not any(current.values())
        else:
            subgates.extend([K,J])
            current = dict(rows)
            for lab,col in ((19,3),(18,5)):
                current,sol = m.solve_row(current,lab,col,gates+(m.k,m.j))
                subs.append(sol)
            assert not any(current.values())
        subgates = tuple(f for f in subgates if not f.is_constant())
        for col,num,den in reversed(subs):
            n,dd = m.evalrow([num,den],points)
            assert dd and primitive([dd],subgates)[0].is_constant()
            points[col] = n,dd
        mat = m.graph(fixed,pivots,points)
        pf = pfaffians(mat)
        ss = tuple(range(6))
        P = pf(ss)
        if mode=='k0':
            assert not P
            continue
        def residual(ij):
            f = pf(ss+ij)
            assert f and P
            return primitive([f/f.gcd(P)],subgates)[0]
        if mode=='j0':
            assert residual((10,11)).is_constant()
            continue
        f,g = (residual(ij) for ij in ((7,11),(10,11)))
        num,den = 2*k*j+k+j,2*(k*k-1)
        assert 4*(den*e-num)==2*(f-g)
        def substitute_e(q):
            n = q.degrees()[0]
            return sum((c*num**l*den**(n-l)*k**t*j**s*h**u*d**v
                        for (l,t,s,u,v),c in q.to_dict().items()),z)
        assert primitive([substitute_e(f)],subgates)[0]==k+j+2
        def line(ij):
            return primitive([substitute_e(residual(ij)).compose(e,k,-k-2,h,d)],
                             (k,k+2,k-1,k+1,k+3))[0]
        # j is a unit already, and j != -1,1 gives k+1,k+3 units on this line.
        assert line((6,11)).gcd(line((7,8))).is_constant()
    print('PASS: both orientations of every one-pole transverse ordinary B2s pair are excluded.')


if __name__=='__main__':
    verify()
