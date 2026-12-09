"""Close the star with eleven arrows and both remaining path supports."""
from itertools import combinations,permutations
from math import prod
import subprocess

from flint import fmpq_mpoly_ctx,fmpq_poly
from verify_scalar_minus_zero_simple_no_binary import singular_command
from verify_scalar_minus_zero_simple_one_binary import (
    EDGES,arrow_supports,eliminate_unit_pivots,normalized_system,spectral_terms,spectrum,
)

CASES={
    (7,38):((3,0,1,2),[(10,'u03'),(3,'u13'),(18,'u23'),(0,'t13'),(14,'t20'),(16,'t23'),(19,'t30')]),
    (13,24):((1,2,3,0),[(25,'u12'),(25,'u23'),(22,'u01'),(28,'t12'),(7,'t23'),(22,'t30'),
                          (19,'t13'),(25,'t32')]),
    (13,25):((1,2,3,0),[(25,'u12'),(22,'u01'),(24,'u23'),(14,'t12'),(7,'t23'),(10,'t13'),
                          (23,'t20'),(12,'t30')]),
}


def determinant(matrix,zero):
    if len(matrix)==1:
        return matrix[0][0]
    return sum(((-1)**j*c*determinant([r[:j]+r[j+1:] for r in matrix[1:]],zero)
                for j,c in enumerate(matrix[0]) if c),zero)


def spectral_conditions(mask,state,base,trim):
    names,left,units,polys=state
    variables=left[1:] if mask==7 else left
    indices=[names.index(v) for v in variables]
    assert any(all(any(t[i] for i in indices) for t,c in unit.terms()) for unit in units)
    rows={}
    for index,poly in enumerate(polys):
        if mask==7 and poly.degrees()[names.index(left[0])]:
            continue
        groups={}
        for powers,c in poly.terms():
            key=tuple(powers[i] for i in indices)
            groups.setdefault(key,{})[powers[-2:]]=c
        degrees={sum(key) for key in groups}
        if len(degrees)==1:
            rows[index]=(next(iter(degrees)),{t:base.from_dict(c) for t,c in groups.items()})
    n=len(indices)
    zero=base.constant(0)
    linears={i:[p.get(tuple(int(k==j) for k in range(n)),zero) for j in range(n)]
             for i,(degree,p) in rows.items() if degree==1}
    if mask==7:
        assert variables==['q0','q1','q2']
        return [(selection,trim(determinant([linears[i] for i in selection],zero)))
                for selection in combinations(linears,n)]
    assert len(linears)==n-1
    kernel=[(-1)**j*determinant([row[:j]+row[j+1:] for row in linears.values()],zero) for j in range(n)]
    common=zero
    for p in kernel:
        if p:
            common=common.gcd(p) if common else p
    assert common
    factor=common/trim(common)
    kernel=[p/factor for p in kernel]
    result=[]
    for i,(degree,row) in rows.items():
        if degree not in (2,3):
            continue
        value=sum((c*prod((v**k for v,k in zip(kernel,t)),start=base.constant(1)) for t,c in row.items()),zero)
        result.append((tuple(linears)+(i,),trim(value)))
    return result


def monic_z(poly,fiber):
    while poly and not poly[-1]:
        poly.pop()
    if not poly:
        return []
    gcd,inverse,_=poly[-1].xgcd(fiber)
    assert gcd.is_one()
    return [(c*inverse)%fiber for c in poly]


def divide_z(dividend,divisor,fiber):
    """Division in (Q[w]/fiber)[z] with monic divisor, coefficients low to high."""
    remainder=dividend[:]
    quotient=[fmpq_poly([]) for _ in range(max(0,len(remainder)-len(divisor)+1))]
    while len(remainder)>=len(divisor):
        shift=len(remainder)-len(divisor)
        scalar=remainder[-1]
        quotient[shift]=scalar
        for i,c in enumerate(divisor):
            remainder[i+shift]=(remainder[i+shift]-scalar*c)%fiber
        while remainder and not remainder[-1]:
            remainder.pop()
    return quotient,remainder


def gcd_z(a,b,fiber):
    a,b=monic_z(a,fiber),monic_z(b,fiber)
    while b:
        remainder=divide_z(a,b,fiber)[1]
        a,b=b,monic_z(remainder,fiber)
    return a


def fiber_condition(constraints,factor,disc):
    def coefficients(poly):
        parts=[[] for _ in range(poly.degrees()[0]+1)]
        for (i,j),v in poly.terms():
            entries=parts[i]
            entries.extend([0]*max(0,j+1-len(entries)))
            entries[j]=v
        return [fmpq_poly(entries) for entries in parts]
    fiber,=coefficients(factor)
    common=[]
    for row in constraints:
        coeffs=[c%fiber for c in coefficients(row)]
        if any(coeffs):
            common=gcd_z(common,coeffs,fiber)
        if len(common)==1:
            break
    assert common
    discriminant=[c%fiber for c in coefficients(disc)]
    while len(common)>1:
        div=gcd_z(common,discriminant,fiber)
        if len(div)==1:
            break
        common,remainder=divide_z(common,div,fiber)
        assert not remainder
    return common


def check_case(mask,index,graph,eqs,units):
    perm,steps=CASES[mask,index]
    edges={tuple(sorted((perm[a],perm[b]))) for i,(a,b) in enumerate(EDGES) if mask>>i&1}
    arcs=tuple(sorted((perm[a],perm[b]) for a,b in graph))
    free,polys=normalized_system(eqs,units,sum(1<<EDGES.index(e) for e in edges),arcs,True)
    state=eliminate_unit_pivots(free,polys,steps)
    names,left,nonzero,polys=state
    base=fmpq_mpoly_ctx.get(['z','w'])
    z,w=base.gens()
    zero,one=base.constant(0),base.constant(1)
    discriminant=z*w*(z-1)*(w-1)*(z-w)*(z+w-1)*(z-w+1)*(z-w-1)

    def trim(poly):
        while poly:
            divisor=poly.gcd(discriminant)
            if divisor.is_constant():
                return poly/poly.leading_coefficient()
            poly=poly/divisor
        return poly

    generators=spectral_conditions(mask,state,base,trim)
    stabilizer=[p for p in permutations(range(4)) if {tuple(sorted((p[a],p[b]))) for a,b in edges}==edges
                and {(p[a],p[b]) for a,b in arcs}==set(arcs)]
    roots=(zero,one,z,w)
    selected={(7,38):((1,3,5),(0,1,2,3)),(13,24):((4,13,23),(0,1,2,3)),
              (13,25):((2,10,19,4),(3,2,1,0))}[mask,index]
    constraints=[]
    initial=None
    for key,value in generators:
        if not value:
            continue
        for p in stabilizer:
            a,b,c=(roots[p[i]]-roots[p[0]] for i in (2,3,1))
            degree=value.total_degree()
            image=trim(sum((v*a**i*b**j*c**(degree-i-j) for (i,j),v in value.terms()),zero))
            if (key,p)==selected:
                initial=image
            if image not in constraints:
                constraints.append(image)
    assert initial is not None
    # Squarefree univariate candidates. Confirm their coverage by an exact resultant calculation.
    if mask==7:
        factors=[2*w**2-2*w+1]
    elif index==24:
        factors=[w-2,2*w-1,w**2+1,3*w**3-w**2-3*w-1,w**4-2*w**3-2*w**2-2*w+1,
                 2*w**5-5*w**4+2*w**3+6*w**2-1]
    else:
        factors=[w+1,2*w-1,w**2-2*w+2,w**4-2*w**3-2*w**2+8*w-4]
    for f in factors:
        irreducible,=f.factor()[1]
        assert irreducible[1]==1 and irreducible[0].total_degree()==f.total_degree()
    possible=prod(factors,start=one)
    for factor,power in initial.factor()[1]:
        common=zero
        for other in sorted(constraints,key=lambda p:(p.total_degree(),len(p))):
            r=trim(factor.resultant(other,0))
            if not r:
                continue
            if not r.is_constant():
                r=r/r.gcd(r.derivative(1))
            common=r if not common else common.gcd(r)
            if (possible%common).is_zero():
                break
        assert common and (possible%common).is_zero()
    survivors=[]
    for factor in factors:
        h=fiber_condition(constraints,factor,discriminant)
        if len(h)==1:
            continue
        survivors.append(factor.total_degree())
        relation=sum((sum((c*w**j for j,c in enumerate(row) if c),zero)*z**i for i,row in enumerate(h)),zero)
        exe,env=singular_command()
        src=['ring R=0,('+','.join([*left,'z','w','iv'])+'),dp;',
             'ideal B=std(ideal('+str(factor)+','+str(relation)+'));',
             'ideal P=reduce(ideal('+','.join(map(str,polys))+'),B);',
             'poly D=reduce('+'*'.join('('+str(u)+')' for u in nonzero)+',B);',
             'ideal G=std(B+P+ideal(iv*D-1));',
             'if(reduce(1,G)==0){print("CHECKED");} quit;']
        result=subprocess.run([exe,'--no-shell','--no-rc','-q'],input='\n'.join(src),text=True,
                              capture_output=True,env=env,check=True)
        assert 'CHECKED' in result.stdout and '?' not in result.stdout
    assert survivors==([3,5] if (mask,index)==(13,24) else [])


def verify():
    roots,units,group,eqs=spectrum(False)
    terms=spectral_terms(eqs,units)
    for mask,index in CASES:
        graph=arrow_supports(mask,terms,group)[index]
        check_case(mask,index,graph,eqs,units)


if __name__=='__main__':
    verify()
    print("PASS: final three three-edge supports excluded over every allowed spectrum")
