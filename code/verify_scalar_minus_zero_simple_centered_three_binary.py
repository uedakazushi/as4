"""Three active binary coefficients at an arbitrary centered simple spectrum."""
from itertools import combinations
import sympy as sp
from exact_gaussian_hilbert import GaussianField
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS,EDGES,Q,U,Z,arrow,arrow_supports,hilbert,native_blocks,normalized_system,
    relations,run_singular,spectral_terms,spectrum,
)


def boundary_contradiction(eqs,units,graph):
    triangle=tuple(e for e in graph if 0 not in e)
    assert len(triangle)==6 and all(b!=0 for a,b in graph)
    assert all(a==0 or (a,b) in triangle for a,b in graph)
    active={*U[:3],*(arrow(e) for e in graph)}
    weight_one=sorted({*U[:3],*(arrow(e) for e in graph if e[0]==0)},key=str)
    fixed={var:0 for var in [*U,*(arrow(e) for e in ARROWS)] if var not in active}
    for eq in eqs:
        powers={sum(pattern) for pattern,c in sp.Poly(eq.xreplace(fixed),*weight_one).terms() if c}
        assert len(powers)<=1
    free,reduced=normalized_system(eqs,units,0,triangle,False)
    iv=sp.Symbol('iv')
    run_singular(free+list(Q)+[Z,iv],reduced+[iv*sp.prod(units)*sp.prod(free)-1],[1])


def verify_supports():
    roots,units,group,eqs=spectrum(True)
    terms=spectral_terms(eqs,units)
    masks={min(sum(1<<EDGES.index(tuple(sorted((p[a],p[b])))) for a,b in triple)
               for p in group) for triple in combinations(EDGES,3)}
    counts={7:89,11:89,13:38,14:24,35:50}
    assert masks==set(counts)
    iv=sp.Symbol('iv')
    for mask,count in counts.items():
        graphs=arrow_supports(mask,terms,group)
        assert len(graphs)==count
        for index,graph in enumerate(graphs):
            if mask==7 and index==86:
                boundary_contradiction(eqs,units,graph)
                continue
            free,polys=normalized_system(eqs,units,mask,graph,False)
            survivor=(mask,index) in ((7,25),(7,33),(11,27))
            if polys==[1]:
                assert not survivor
                continue
            targets=[1]
            if survivor:
                h=2*Z-1
                targets=[h**2+1,Q[0]**2-1,Q[1]-Z*Q[0],Q[2]-(1-Z)*Q[0]]
                if mask==11:
                    assert graph==((0,3),(1,3),(2,0),(2,1))
                    targets.extend([U[0]-2*Q[2],U[1]-Q[1],U[3]-Q[1],arrow((2,1))-h])
                elif index==25:
                    assert graph==((0,2),(0,3),(2,1),(3,1))
                    targets.extend([U[0]-2*Q[1],U[1]-Q[2],U[2]-Q[2],arrow((3,1))+h])
                else:
                    assert graph==((0,1),(0,2),(0,3),(2,1),(3,1))
                    v=U[2]
                    targets.extend([U[1]-v,U[0]*v-1,arrow((2,1))-2*v*Q[1],arrow((3,1))-2*v*Q[2]])
            polys.append(iv*sp.prod(units)*sp.prod(free)-1)
            run_singular(free+list(Q)+[Z,iv],polys,targets)


def verify_presentations():
    v=sp.Symbol('v')
    field=GaussianField([v])
    for h in (sp.I,-sp.I):
        z=(1+h)/2
        roots=(0,1,z,1-z)
        names,gram,mixed,curve=native_blocks(roots)
        for sign in (-1,1):
            a,b=sign*z,sign*(1-z)
            cases=(
                ({U[0]:2*a,U[1]:b,U[2]:b},{(0,2):1,(0,3):1,(2,1):1,(3,1):-h}),
                ({U[0]:1/v,U[1]:v,U[2]:v},{(0,1):1,(0,2):1,(0,3):1,(2,1):2*v*a,(3,1):2*v*b}),
                ({U[0]:2*b,U[1]:a,U[3]:a},{(0,3):1,(1,3):1,(2,0):1,(2,1):h}),
            )
            for binary,arrows in cases:
                values={sp.Symbol(n):0 for n in names}
                values.update(dict(zip(Q,(sign,a,b))))
                values.update(binary)
                values.update({arrow(e):c for e,c in arrows.items()})
                g=gram.xreplace(values)
                assert (g*mixed.inv().T*curve.xreplace(values)-mixed).applyfunc(sp.simplify).is_zero_matrix
                matrix=relations(roots,g)
                data=[[(r//4,r%4,field.from_sympy(matrix[r,c])) for r in range(16) if matrix[r,c]]
                      for c in range(6)]
                assert hilbert(data,field,3)[0]==[1,4,10,21]


if __name__=='__main__':
    verify_supports()
    verify_presentations()
    print("PASS: all 290 centered supports with exactly three binary coefficients")
