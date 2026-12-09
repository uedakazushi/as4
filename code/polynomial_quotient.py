"""Exact one-parameter quotient bases, with finite minors controlling every fiber."""
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_clifford_ore_repeated import modular_pivots


def quotient_with_fiber_certificate(input_rows, columns, P, expected_dimension, forbidden, native):
    """P=Q(zeta8)[t]; forbidden is inverted. native serializes P-elements.

    Constant Gaussian operations are invertible in P. A finite list of maximal
    residual minors has gcd supported on forbidden, certifying constant rank on
    that open set. The rational quotient map is verified on the original rows.
    """
    original=[row.copy() for row in input_rows]
    rows=[row.copy() for row in input_rows if any(row)]
    pivots=[];remaining=list(range(columns));k=0
    while True:
        loc=next(((i,j) for i in range(k,len(rows)) for j in remaining
                  if rows[i][j] and rows[i][j].is_ground),None)
        if loc is None:break
        i,j=loc;rows[k],rows[i]=rows[i],rows[k]
        constant=rows[k][j].get((0,),P.domain.zero)
        factor=P.convert(P.domain.one/constant,P.domain)
        rows[k]=[e*factor for e in rows[k]]
        nonzero=[c for c,e in enumerate(rows[k]) if e]
        for r in range(len(rows)):
            if r==k or not rows[r][j]:continue
            scalar=rows[r][j]
            for c in nonzero:rows[r][c]-=scalar*rows[k][c]
        pivots.append(j);remaining.remove(j);k+=1
    residual=[[rows[r][j] for j in remaining] for r in range(k,len(rows))
              if any(rows[r][j] for j in remaining)]
    D=P.get_field()
    if residual:
        matrix=DomainMatrix([[D.convert(e,P) for e in row] for row in residual],
                            (len(residual),len(remaining)),D)
        echelon,new_pivots=matrix.rref(method='GJ');reduced=echelon.to_list()
    else:reduced=[];new_pivots=[]
    residual_rank=len(new_pivots)
    assert k+residual_rank==columns-expected_dimension
    # Modular values select minors only. Their determinants and gcd are exact.
    def mod_coefficient(co):
        return sum(int(v.numerator)*pow(int(v.denominator)%17,-1,17)*
                   pow(2,len(co.to_list())-1-i,17) for i,v in enumerate(co.to_list()))%17
    def mod_polynomial(poly,t):
        return sum(mod_coefficient(co)*pow(t,power[0],17) for power,co in poly.items())%17
    def supported(value):
        if not value:return False
        for _ in range(120):
            if value.is_ground:return True
            common=value.gcd(forbidden)
            if common.is_ground:return False
            value=value.exquo(common)
        return False
    gcd=P.zero;minors=[]
    if residual_rank:
        for parameter in [0,-1,1,2,3,4,5,6]:
            sample=sp.Matrix([[mod_polynomial(e,parameter) for e in row] for row in residual])
            rr=modular_pivots(sample.T);cc=modular_pivots(sample[rr,:])
            if len(rr)!=residual_rank:continue
            determinant=DomainMatrix([[residual[i][j] for j in cc] for i in rr],
                                     (residual_rank,residual_rank),P).det()
            assert determinant
            gcd=determinant if not gcd else gcd.gcd(determinant)
            minors.append({'selected_at':parameter,'rows':rr,'columns':cc,
                           'determinant':native(determinant)})
            if supported(gcd):break
        assert supported(gcd)
    else:gcd=P.one
    fullrows=[[D.convert(e,P) for e in row] for row in rows[:k]]
    for rr,pp in zip(reduced,new_pivots):
        new=[D.zero]*columns
        for j,c in enumerate(remaining):new[c]=rr[j]
        for row in fullrows:
            scalar=row[remaining[pp]]
            if scalar:
                for c in remaining:row[c]-=scalar*new[c]
        fullrows.append(new)
    pivots += [remaining[j] for j in new_pivots]
    free=[j for j in range(columns) if j not in pivots]
    coordinates=[[D.zero]*len(free) for _ in range(columns)]
    for j,c in enumerate(free):coordinates[c][j]=D.one
    for row,c in zip(fullrows,pivots):
        for j,f in enumerate(free):coordinates[c][j]=-row[f]
    relations=DomainMatrix([[D.convert(e,P) for e in row] for row in original],
                          (len(original),columns),D)
    coord=DomainMatrix(coordinates,(columns,len(free)),D)
    assert (relations*coord).is_zero_matrix
    return D,coordinates,{'unit_pivots':k,'residual_shape':[len(residual),len(remaining)],
                         'residual_rank':residual_rank,'free_columns':free,
                         'uniform_rank_minors':minors,'minor_gcd':native(gcd),
                         'inverted_polynomial':native(forbidden),
                         'original_relations_times_quotient':'zero'}
