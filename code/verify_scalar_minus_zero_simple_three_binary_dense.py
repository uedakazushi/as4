"""Reduce all three binary graphs to their eleven- and twelve-arrow supports."""
import subprocess
from itertools import combinations,permutations
from math import prod
import sympy as sp
from verify_scalar_minus_zero_simple_no_binary import singular_command,run_singular,OPEN
from flint import fmpq_mpoly_ctx
from verify_scalar_minus_zero_simple_one_binary import (
    W,Z,arrow_supports,eliminate_unit_pivots,normalized_system,spectral_minors,spectral_terms,spectrum,
)
from verify_scalar_minus_zero_simple_two_binary import contradict_on_spectral_graph
from verify_scalar_minus_zero_simple_noncentral_three_binary import REMAINING

PIVOTS={
    (7,39):[(23, 'u01'), (28, 'u02'), (24, 'u03'), (22, 't13'), (24, 't23'), (11, 't21')],
    (11,39):[(26, 'u12'), (23, 'u01'), (13, 'u02'), (27, 't21'), (14, 't12'), (13, 't13'), (24, 't23'), (21, 'q1'), (13, 'q0')],
    (11,38):[(9, 'u02'), (17, 'u12'), (21, 'u01'), (27, 't21'), (14, 't12'), (19, 't13'), (20, 'q1'), (14, 'q0')],
    (7,34):[(11, 'u02'), (16, 'u03'), (3, 'u01'), (24, 't20'), (19, 't23'), (1, 't32'), (3, 't30')],
    (7,36):[(11, 'u02'), (16, 'u03'), (3, 'u01'), (24, 't20'), (19, 't23'), (1, 't13'), (24, 'q0'), (6, 'q1')],
    (7,37):[(6, 'u01'), (1, 'u02'), (10, 'u03'), (1, 't23'), (23, 't31'), (10, 't32'), (20, 't30'), (0, 'q0')],
    (11,34):[(29, 'u02')],
    (11,35):[(1, 'u01')],
    (11,36):[(29, 'u02')],
    (11,37):[(3, 'u01'), (16, 'u12'), (8, 'u02'), (15, 't12'), (21, 't21'), (25, 't30'), (7, 't32'), (15, 'q0')],
    (13,21):[(4, 'u01'), (14, 'u03'), (15, 'u12'), (28, 't10'), (18, 't13'), (9, 't30'), (13, 't23'), (20, 'q0')],
    (13,22):[(4, 'u01')],
    (13,23):[(2, 'u01'), (6, 'u03'), (6, 'u12'), (8, 't32'), (14, 't30'), (0, 't31'), (4, 't23'), (0, 'q0')],
}


def triangulated_projection(free,eqs,graph,steps,full):
    names,remaining,units,polys=eliminate_unit_pivots(free,eqs,steps)
    assert remaining==['t30','t32','q2']
    indices=[names.index(v) for v in remaining]
    base=fmpq_mpoly_ctx.get(['z','w'])
    z,w=base.gens()
    one,zero=base.constant(1),base.constant(0)
    discriminant=z*w*(z-1)*(w-1)*(z-w)*(z+w-1)*(z-w+1)*(z-w-1)
    def trim(poly):
        while poly:
            factor=poly.gcd(discriminant)
            if factor.is_constant():
                return poly/poly.leading_coefficient()
            poly=poly/factor
        return poly
    rows=[]
    for poly in polys:
        coeffs={}
        for powers,value in poly.terms():
            pattern=tuple(powers[i] for i in indices)
            coeffs.setdefault(pattern,{})[powers[-2:]]=value
        common=[min(t[j] for t in coeffs) if name.startswith('t') else 0 for j,name in enumerate(remaining)]
        rows.append({tuple(x-y for x,y in zip(t,common)):base.from_dict(c) for t,c in coeffs.items()})

    def minor(which):
        indices_=tuple(map(int,which.split('-')))
        patterns=sorted(set().union(*(rows[i] for i in indices_)))
        assert len(patterns)==len(indices_) and any(t[-1]==0 for t in patterns)
        matrix=[[rows[i].get(t,zero) for t in patterns] for i in indices_]
        previous=one
        for k in range(len(matrix)-1):
            pivot_row=next(i for i in range(k,len(matrix)) if matrix[i][k])
            matrix[k],matrix[pivot_row]=matrix[pivot_row],matrix[k]
            pivot=matrix[k][k]
            for i in range(k+1,len(matrix)):
                for j in range(k+1,len(matrix)):
                    matrix[i][j]=(matrix[i][j]*pivot-matrix[i][k]*matrix[k][j])/previous
            previous=pivot
        return trim(matrix[-1][-1])

    if full:
        first=minor('20-21')
        certificates={0:[('2-4-5-12-19','1203'),('2-4-5-12-19','2103'),('2-4-5-12-15','0123'),
                         ('2-4-5-12-15','0213'),('2-4-5-10-15','1023'),('2-4-5-12-15','1203')]}
    else:
        first=minor('20-24')
        certificates={0:[('20-23','0123'),('23-24','0123'),('20-23','1023'),('2-10-11-22','0123'),
                         ('2-10-11-22','1023')],
                      1:[('20-23','0123'),('23-24','0123'),('20-23','1023'),('2-4-10-11','1023'),
                         ('2-4-10-11','0123')]}
    roots=(zero,one,z,w)
    for slot,checks in certificates.items():
        common=zero
        for selection,perm in checks:
            p=tuple(map(int,perm))
            assert p[3]==3 and {(p[a],p[b]) for a,b in graph}==set(graph)
            source=minor(selection)
            a,b,c=(roots[p[i]]-roots[p[0]] for i in (2,3,1))
            degree=source.total_degree()
            transformed=trim(sum((v*a**t[0]*b**t[1]*c**(degree-sum(t)) for t,v in source.terms()),zero))
            projection=trim(first.resultant(transformed,slot))
            assert projection
            if not projection.is_constant():
                projection=projection/projection.gcd(projection.derivative(1-slot))
            common=projection if not common else common.gcd(projection)
        expected=one if full else (w if slot==0 else z)-one/2
        assert trim(common)==expected


def complete_star(free,equations,graph,steps):
    names,left,units,polys=eliminate_unit_pivots(free,equations,steps)
    assert left==['t30','t31','t32','q0','q1','q2'] and len(graph)==12
    base=fmpq_mpoly_ctx.get(['z','w'])
    z,w=base.gens()
    zero,one=base.constant(0),base.constant(1)
    indices=[names.index(v) for v in left]
    discriminant=z*w*(z-1)*(w-1)*(z-w)*(z+w-1)*(z-w+1)*(z-w-1)

    def trim(poly):
        while poly:
            divisor=poly.gcd(discriminant)
            if divisor.is_constant():
                return poly/poly.leading_coefficient()
            poly=poly/divisor
        return poly

    rows=[]
    for index in (4,15,20,22,25,26):
        coeffs={}
        for powers,c in polys[index].terms():
            pattern=tuple(powers[i] for i in indices)
            coeffs.setdefault(pattern,{})[powers[-2:]]=c
        # Divide each row by its common torus monomial multiplying the q terms.
        shift,={t[:3] for t in coeffs if any(t[3:])}
        rows.append({tuple(a-b for a,b in zip(t[:3],shift))+t[3:]:base.from_dict(c) for t,c in coeffs.items()})
    columns=sorted(set().union(*rows))
    assert len(columns)==5 and any(not any(t[3:]) for t in columns)
    matrix=[[row.get(t,zero) for t in columns] for row in rows]

    def det(mat):
        if len(mat)==1:
            return mat[0][0]
        return sum(((-1)**j*c*det([r[:j]+r[j+1:] for r in mat[1:]])
                    for j,c in enumerate(mat[0]) if c),zero)

    roots=(zero,one,z,w)
    constraints=[]
    for square in combinations(matrix,5):
        value=trim(det(square))
        if not value:
            continue
        for p in permutations((1,2,3)):
            a,b,c=roots[p[1]],roots[p[2]],roots[p[0]]
            degree=value.total_degree()
            image=trim(sum((v*a**t[0]*b**t[1]*c**(degree-sum(t)) for t,v in value.terms()),zero))
            if image not in constraints:
                constraints.append(image)
    assert len(constraints)==24
    sextic=w**6-3*w**5+6*w**4-5*w**3+6*w**2-3*w+1
    special=[(w+1,one),(3*w**2-3*w+1,z-3*w+1),(w**2-3*w+3,z+w-3),
             (w**2-w+1,3*z-w-1),(w**2+w+1,z**2+2*z*w+2*z+w),
             (sextic,5*z-4*w**5+11*w**4-20*w**3+15*w**2-19*w+6)]
    possible=prod((f for f,target in special),start=one)
    for factor,power in constraints[0].factor()[1]:
        common=zero
        for poly in constraints:
            r=trim(factor.resultant(poly,0))
            if not r:
                continue
            if not r.is_constant():
                r=r/r.gcd(r.derivative(1))
            common=r if not common else common.gcd(r)
            if common and (possible%common).is_zero():
                break
        assert common and (possible%common).is_zero()
    aux=sp.Symbol('iv')
    varlist=[*left,'z','w','iv']
    exe,env=singular_command()
    for fiber,target in special:
        run_singular([Z,W,aux],[*map(str,constraints),str(fiber),aux*sp.prod(OPEN)-1],[str(target)])
        if target==one:
            continue
        # Reduce every coefficient and the open condition on the required finite spectral fiber.
        src=['ring R=0,('+','.join(varlist)+'),dp;',
             'ideal B=std(ideal('+str(fiber)+','+str(target)+'));',
             'ideal P=reduce(ideal('+','.join(map(str,polys))+'),B);',
             'poly D=reduce('+'*'.join('('+str(u)+')' for u in units)+',B);',
             'ideal G=std(B+P+ideal(iv*D-1));',
             'if(reduce(1,G)==0){print("CHECKED");} quit;']
        result=subprocess.run([exe,'--no-shell','--no-rc','-q'],input='\n'.join(src),text=True,
                              capture_output=True,env=env,check=True)
        assert 'CHECKED' in result.stdout and '?' not in result.stdout


def verify():
    roots,units,group,eqs=spectrum(False)
    terms=spectral_terms(eqs,units)
    direct={(7,34),(11,34),(11,35),(11,36),(13,22)}
    for mask in (7,11,13):
        graphs=arrow_supports(mask,terms,group)
        remaining=sorted(REMAINING[mask]-{i for m,i in PIVOTS if m==mask})
        assert [len(graphs[i]) for i in remaining]=={11:[],7:[11],13:[11,12]}[mask]
        for index in sorted(REMAINING[mask]-set(remaining)):
            graph=graphs[index]
            free,reduced=normalized_system(eqs,units,mask,graph,True)
            steps=PIVOTS[mask,index]
            if (mask,index)==(7,39):
                complete_star(free,reduced,graph,steps)
            elif mask==11 and index in (38,39):
                triangulated_projection(free,reduced,graph,steps,index==39)
            elif (mask,index) in direct:
                names,left,nonzero,polys=eliminate_unit_pivots(free,reduced,steps)
                assert any(p.is_one() for p in polys)
            elif (mask,index) in ((7,36),(13,21)):
                if mask==7:
                    targets=[Z+W-3,W**2-3*W+3]
                else:
                    targets=[Z*(W+1)-W**2-1]
                state=spectral_minors(free,reduced,steps,targets)
                ring=fmpq_mpoly_ctx.get(state[0])
                w=ring.gens()[-1]
                if mask==7:
                    contradict_on_spectral_graph(*state,'z',3-w,ring.constant(1),[w**2-3*w+3])
                else:
                    # w=-1 would force 2=0 in the required spectral equation.
                    contradict_on_spectral_graph(*state,'z',w**2+1,w+1,[])
            else:
                spectral_minors(free,reduced,steps)


if __name__=='__main__':
    verify()
    print("PASS: thirteen dense supports excluded, including every triangle; three star and path supports remain")
