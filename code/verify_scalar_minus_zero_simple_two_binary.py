"""Classify the ternary supports when exactly two binary coefficients occur."""
from itertools import combinations,combinations_with_replacement
from math import prod
from flint import fmpq_mpoly,fmpq_mpoly_ctx
import sympy as sp
from exact_gaussian_hilbert import GaussianField
from verify_scalar_minus_zero_simple_one_binary import (
    EDGES,OPEN,Q,U,W,Z,arrow,eliminate_unit_pivots,spectral_minors,arrow_supports,hilbert,native_blocks,normalized_system,
    relations,run_singular,spectral_terms,spectrum,
)


def orbit_masks(group):
    masks=set()
    for pair in combinations(EDGES,2):
        masks.add(min(sum(1<<EDGES.index(tuple(sorted((p[a],p[b])))) for a,b in pair) for p in group))
    return masks


STEPS={
    51:[(12, 't12'), (12, 't21'), (2, 'q0'), (7, 'q1'), (20, 't20'), (16, 't23'), (2, 'u01'), (1, 'u02')],
    52:[(17, 't12'), (17, 't21'), (3, 'q0'), (6, 't23'), (9, 't32'), (20, 'u02')],
    54:[(12, 't12'), (12, 't21'), (2, 'q0'), (7, 'q1'), (20, 't20'), (16, 't13'), (6, 't23'), (5, 'u01')],
    55:[(17, 't12'), (17, 't13'), (16, 't21'), (3, 'q0'), (16, 't23'), (12, 'u02'), (7, 't32')],
    58:[(8, 'u02'), (3, 'u01'), (22, 't21'), (26, 't23'), (15, 't30'), (17, 't32')],
    59:[(13, 'u02'), (2, 'u01'), (22, 't13'), (26, 't21'), (22, 't23'), (19, 't30'), (7, 't32')],
}


def verify_spectral_curve(free,eqs,index):
    names,remaining,units,polys=eliminate_unit_pivots(free,eqs,STEPS[index])
    ring=fmpq_mpoly_ctx.get(names)
    z,w=ring.gens()[-2:]
    one=ring.constant(1)
    aux=sp.Symbol('iv')
    indices=[names.index(v) for v in remaining]
    base=[str(p) for p in polys if all(p.degrees()[i]==0 for i in indices)]
    targets=([Z-3*W+1,3*W**2-3*W+1] if index==54 else [Z**2+1-(Z+1)*W])
    run_singular([Z,W,aux],base+[aux*sp.prod(OPEN)-1],targets)
    if index==54:
        removed='z'
        numerator,denominator=3*w-1,one
        extra=[3*w**2-3*w+1]
    else:
        removed='w'
        numerator,denominator=z**2+1,z+1
        # At z=-1 the spectral relation would read 2=0.
        extra=[]
    contradict_on_spectral_graph(names,remaining,units,polys,removed,numerator,denominator,extra)


def contradict_on_spectral_graph(names,remaining,units,polys,removed,numerator,denominator,extra):
    ring=fmpq_mpoly_ctx.get(names)
    one=ring.constant(1)
    zero=ring.constant(0)
    slot=names.index(removed)

    def substitute(poly):
        degree=poly.degrees()[slot]
        coefficients=[{} for _ in range(degree+1)]
        for powers,scalar in poly.terms():
            exponents=list(powers)
            n=exponents[slot]
            exponents[slot]=0
            coefficients[n][tuple(exponents)]=scalar
        return sum((ring.from_dict(c)*numerator**j*denominator**(degree-j)
                    for j,c in enumerate(coefficients) if c),zero)

    factors=[]
    for unit in [*units,denominator]:
        image=substitute(unit)
        assert image
        for factor,power in image.factor()[1]:
            if factor not in factors:
                factors.append(factor)
    nonzero=prod(factors,start=one)
    conditions=[str(f) for f in extra]
    for poly in polys:
        value=substitute(poly)
        while value:
            divisor=value.gcd(nonzero)
            if divisor.is_constant():
                conditions.append(str(value/value.leading_coefficient()))
                break
            value=value/divisor
    variables=[*remaining,*[v for v in ('z','w') if v!=removed],'iv']
    run_singular(variables,conditions+['iv*('+str(nonzero)+')-1'],[1])


def exclude_disjoint_full(free,eqs):
    steps=[(1,'u03'),(19,'u12'),(0,'t13'),(1,'t30'),(7,'t23'),(17,'q0')]
    names,remaining,units,polys=eliminate_unit_pivots(free,eqs,steps)
    assert remaining==['t31','t32','q1','q2']
    indices=[names.index(v) for v in remaining]
    assert fmpq_mpoly_ctx.get(names).gens()[indices[0]] in units
    ring=fmpq_mpoly_ctx.get(['z','w'])
    z,w=ring.gens()
    zero=ring.constant(0)
    one=ring.constant(1)
    discriminant=z*w*(z-1)*(w-1)*(z-w)*(z+w-1)*(z-w-1)*(z-w+1)

    def trim(poly):
        while poly:
            common=poly.gcd(discriminant)
            if common.is_constant():
                return poly/poly.leading_coefficient()
            poly=poly/common
        return poly

    homogeneous={1:[],2:[]}
    for poly in polys:
        groups={}
        for powers,coeff in poly.terms():
            pattern=tuple(powers[i] for i in indices)
            groups.setdefault(pattern,{})[powers[-2:]]=coeff
        degrees={sum(pattern) for pattern in groups}
        for degree in homogeneous:
            if degrees=={degree}:
                homogeneous[degree].append({t:ring.from_dict(c) for t,c in groups.items()})
    linear,=homogeneous[1]
    assert len(homogeneous[2])==8
    def basis(i):
        return tuple(int(j==i) for j in range(4))
    def pair(i,j):
        return tuple(int(i==k)+int(j==k) for k in range(4))
    monomials=[pair(i,j) for i,j in combinations_with_replacement(range(4),2)]
    linear_rows=[]
    for i in range(4):
        row={pair(i,j):linear.get(basis(j),zero) for j in range(4)}
        linear_rows.append([row.get(t,zero) for t in monomials])
    quadratics=sorted(([p.get(t,zero) for t in monomials] for p in homogeneous[2]),
                      key=lambda row:sum(map(len,row)))

    def minor(selection):
        matrix=[row[:] for row in linear_rows]+[quadratics[int(i)][:] for i in selection]
        previous=one
        for k in range(9):
            pivot_row=next((i for i in range(k,10) if matrix[i][k]),None)
            if pivot_row is None:
                return zero
            matrix[k],matrix[pivot_row]=matrix[pivot_row],matrix[k]
            pivot=matrix[k][k]
            for i in range(k+1,10):
                for j in range(k+1,10):
                    matrix[i][j]=(matrix[i][j]*pivot-matrix[i][k]*matrix[k][j])/previous
            previous=pivot
        return trim(matrix[-1][-1])

    factors=minor('012456').factor()[1]
    assert sorted(f.total_degree() for f,power in factors)==[10,21]
    selections={10:'023456 123456 023457 123457 012345 023467 123467 023567 123567 012346',
                21:'012467 012457 023457 123457 012345'}
    cache={}
    projections=[one,one]
    for factor,power in factors:
        chosen=selections[factor.total_degree()].split()
        for selection in chosen:
            if selection not in cache:
                cache[selection]=minor(selection)
        for eliminated in range(2):
            common=zero
            for selection in chosen:
                resultant=trim(factor.resultant(cache[selection],eliminated))
                assert resultant
                if not resultant.is_constant():
                    resultant=resultant/resultant.gcd(resultant.derivative(1-eliminated))
                common=resultant if not common else common.gcd(resultant)
            projections[eliminated]*=trim(common)
    p=sp.Poly(sp.sympify(str(projections[1])),Z)
    r=sp.Poly(sp.sympify(str(projections[0])),W)
    reciprocal=sp.Poly.from_list(p.all_coeffs()[::-1],Z)
    transformed=sp.Poly(sum(c*W**t[0]*(W-1)**(r.degree()-t[0]) for t,c in r.terms()),W)
    assert p.gcd(reciprocal).monic().as_expr()==Z**2-Z+1
    assert r.gcd(transformed).monic().as_expr()==W-2
    assert sp.gcd(Z**2-Z+1,(1-Z)-2)==1


def coefficient_supports(central):
    roots,units,group,eqs=spectrum(central)
    terms=spectral_terms(eqs,units)
    counts={3:112,6:63,12:7,33:8} if central else {3:60,12:4}
    assert orbit_masks(group)==set(counts)
    iv=sp.Symbol('iv')
    two=((0,3),(2,1))
    three=((0,1),(0,3),(2,1))
    for mask,count in counts.items():
        graphs=arrow_supports(mask,terms,group)
        assert len(graphs)==count
        for index,graph in enumerate(graphs):
            if not central and mask==3 and graph==((0,3),(1,2)):
                # The transposition of eigenlines 1 and 2 fixes the binary support.
                graph=two
            survivor=mask==3 and graph in (two,three)
            free,polys=normalized_system(eqs,units,mask,graph,not central and len(graph)>=8)
            if polys==[1]:
                assert not survivor
                continue
            if not central and mask==12 and len(graph)==12:
                exclude_disjoint_full(free,polys)
                continue
            if not central and mask==3 and index in STEPS:
                if index in (52,54,55):
                    verify_spectral_curve(free,polys,index)
                else:
                    spectral_minors(free,polys,STEPS[index])
                continue
            d=roots[2]-roots[3]
            targets=[1]
            if survivor:
                targets=[d**2+1,Q[0]**2-1,Q[1]-Q[0]*(1-roots[3]),Q[2]-Q[0]*(1-roots[2]),
                         U[0]-Q[0]*(1+d),2*U[1]-Q[0]*(1-d)]
            polys.append(iv*sp.prod(units)*sp.prod(free)-1)
            run_singular(free+list(Q)+([Z] if central else [Z,W])+[iv],polys,targets)


def degree_three():
    field=GaussianField([W])
    for d in (sp.I,-sp.I):
        roots=(0,1,W+d,W)
        names,gram,mixed,curvature=native_blocks(roots)
        for sign in (-1,1):
            for extra in (0,1):
                values={sp.Symbol(n):0 for n in names}
                values.update({U[0]:sign*(1+d),U[1]:sign*(1-d)/2,Q[0]:sign,Q[1]:sign*(1-W),
                               Q[2]:sign*(1-W-d),arrow((0,3)):1,arrow((2,1)):1,arrow((0,1)):extra})
                g=gram.xreplace(values)
                assert (g*mixed.inv().T*curvature.xreplace(values)-mixed).applyfunc(sp.cancel).is_zero_matrix
                matrix=relations(roots,g)
                data=[[(r//4,r%4,field.from_sympy(matrix[r,j])) for r in range(16) if matrix[r,j]]
                      for j in range(6)]
                assert hilbert(data,field,3)[0]==[1,4,10,21]


if __name__=='__main__':
    coefficient_supports(True)
    coefficient_supports(False)
    degree_three()
    print("PASS: all 190 centered supports and all 64 noncentered supports")
