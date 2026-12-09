"""Exclude 90 of the 106 noncentral three-edge arrow supports."""
from itertools import combinations
import sympy as sp
from flint import fmpq,fmpq_mat
from exact_gaussian_hilbert import GaussianField
from verify_scalar_minus_zero_simple_no_binary import field,inverse
from verify_scalar_minus_zero_simple_one_binary import (
    EDGES,Q,U,W,Z,arrow,arrow_supports,hilbert,native_blocks,normalized_system,relations,
    run_singular,spectral_terms,spectrum,
)

# Positions start at zero in the ordered orbit list, by size then lexicographic order.
REMAINING={7:{34,36,37,38,39},11:{34,35,36,37,38,39},13:{21,22,23,24,25}}


def equilateral_extensions():
    roots=(0,1,3*W-1,W)
    names,gram,mixed,curve=native_blocks(roots)
    mi=mixed.inv().T.applyfunc(lambda x:field(x.as_numer_denom()[0])*inverse(x.as_numer_denom()[1]))
    for sign in (-1,1):
        h=sign*W
        known=dict(t01=1,t02=1,t10=-sp.Rational(4,3),t12=-2*h,t20=sp.Rational(8,3)-4*W,t21=-2*h,
                   q2=h,q1=(3*W-2)*h,q0=(1-3*W)*h)
        for sink in (False,True):
            extra=[U[i] for i,edge in enumerate(EDGES) if (3 not in edge)==sink]
            extra.extend(arrow((i,3) if sink else (3,i)) for i in range(3))
            values={sp.Symbol(n):sp.Symbol(n) if sp.Symbol(n) in extra else field(known.get(n,0)) for n in names}
            polys=[field(p) for p in gram.xreplace(values)*mi*curve.xreplace(values)-mixed]
            matrix,rhs=sp.linear_eq_to_matrix(polys,extra)
            assert rhs.is_zero_matrix
            rows=[]
            for r in range(matrix.rows):
                a=[fmpq(str(p.coeff(W,0))) for p in matrix.row(r)]
                b=[fmpq(str(p.coeff(W,1))) for p in matrix.row(r)]
                rows.extend([a+[-c/3 for c in b],b+[x+y for x,y in zip(a,b)]])
            assert fmpq_mat(rows).rank()==12


def verify_supports():
    roots,units,group,eqs=spectrum(False)
    terms=spectral_terms(eqs,units)
    masks={min(sum(1<<EDGES.index(tuple(sorted((p[a],p[b])))) for a,b in triple)
               for p in group) for triple in combinations(EDGES,3)}
    counts={7:40,11:40,13:26}
    assert masks==set(counts)
    iv=sp.Symbol('iv')
    for mask,count in counts.items():
        graphs=arrow_supports(mask,terms,group)
        assert len(graphs)==count
        for index,graph in enumerate(graphs):
            if index in REMAINING[mask]:
                assert len(graph)>=9
                continue
            if (mask==7 and index in (29,31,33)) or (mask==11 and index in (27,30,33)):
                isolated=0 if mask==7 else 3
                assert sum(isolated not in e for e in graph)==6
                assert all((e[1] if mask==7 else e[0])!=isolated for e in graph)
                continue
            free,polys=normalized_system(eqs,units,mask,graph,len(graph)>=8)
            survivor=mask==7 and index in (8,13)
            if polys==[1]:
                assert not survivor
                continue
            targets=[1]
            if survivor and index==8:
                assert graph==((0,1),(0,2),(1,3),(2,3))
                targets=[(Z-1)**2+W**2,Q[2]**2-W**2,W*Q[1]-Q[2]*(W-1),W*Q[0]-Q[2]*(W-Z),
                         U[2]-Q[0]+Q[1]-Q[2],U[0]-U[1],(Z-W-1)*U[1]-Q[1]+Q[2],W*arrow((2,3))-Z+1]
            if survivor and index==13:
                assert graph==((0,1),(0,2),(0,3),(1,2),(3,2))
                targets=[Z**2+(W-1)**2,Q[1]**2-Z**2,Z*Q[2]-Q[1]*(Z-1),Z*Q[0]-Q[1]*(Z-W),
                         (W-1)*arrow((1,2))-Z*arrow((3,2)),U[0]-U[2],U[1]*U[2]-1,
                         2*U[2]*Q[1]-arrow((1,2))-arrow((3,2))]
            polys.append(iv*sp.prod(units)*sp.prod(free)-1)
            run_singular(free+list(Q)+[Z,W,iv],polys,targets)


def verify_presentations():
    v=sp.Symbol('v')
    field_=GaussianField([W,v])
    w=W
    for d in (sp.I,-sp.I):
        for sign in (-1,1):
            for row in (0,1):
                if row==0:
                    z=1+d*w
                    a=sign/((1-d)*w)
                    binary=(a,a,sign*(1+w-z))
                    opposite=(sign*(w-z),sign*(w-1),sign*w)
                    arrows={(0,1):1,(0,2):1,(1,3):1,(2,3):d}
                else:
                    z=d*(w-1)
                    a=v*(1+d)/(2*sign*z)
                    binary=(a,1/a,a)
                    opposite=(sign*(z-w),sign*z,sign*(z-1))
                    arrows={(0,1):1,(0,2):1,(0,3):1,(1,2):d*v,(3,2):v}
                roots=(0,1,z,w)
                names,gram,mixed,curve=native_blocks(roots)
                sub={sp.Symbol(n):0 for n in names}
                sub.update(zip(U[:3],binary))
                sub.update(zip(Q,opposite))
                sub.update({arrow(e):c for e,c in arrows.items()})
                g=gram.xreplace(sub)
                assert (g*mixed.inv().T*curve.xreplace(sub)-mixed).applyfunc(sp.cancel).is_zero_matrix
                matrix=relations(roots,g)
                relations_=[[(r//4,r%4,field_.from_sympy(matrix[r,c])) for r in range(16) if matrix[r,c]]
                            for c in range(6)]
                assert hilbert(relations_,field_,3)[0]==[1,4,10,21]


if __name__=='__main__':
    equilateral_extensions()
    verify_supports()
    verify_presentations()
    print("PASS: 90 noncentral three-edge supports excluded, including every support of size at most eight")
