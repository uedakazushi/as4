"""Four distinct eigenlines and exactly one nonzero alternating binary coefficient."""
from itertools import combinations,permutations
from math import prod
from flint import fmpq_mpoly,fmpq_mpoly_ctx
import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_zero_simple_no_binary import (
    ARROWS,EDGES,OPEN,Q,SPECTRUM,VERTICES,W,Z,arrow,forest,native_blocks,run_singular,
)

U=tuple(sp.Symbol('u%d%d'%edge) for edge in EDGES)
T=tuple(arrow(edge) for edge in ARROWS)


def spectrum(central):
    roots=(0,1,Z,1-Z) if central else SPECTRUM
    differences=(Z,Z-1,2*Z-1) if central else OPEN
    units={factor for factor,power in sp.factor_list(sp.prod(differences))[1]}
    group=[p for p in permutations(VERTICES) if not central or set(p[:2]) in ({0,1},{2,3})]
    _,gram,mixed,curve=native_blocks(roots)
    equations=[sp.cancel(f).as_numer_denom()[0] for f in gram*mixed.inv().T*curve-mixed]
    return roots,units,group,equations


def spectral_terms(equations,units):
    result=[]
    for eq in equations:
        row=[]
        for powers,coefficient in sp.Poly(eq,*(U+T+Q)).terms():
            binary=sum(1<<i for i in range(6) if powers[i])
            arrows=sum(1<<i for i in range(12) if powers[i+6])
            constant=not any(powers[18:]) and all(f in units for f,n in sp.factor_list(coefficient)[1])
            row.append((binary,arrows,constant))
        result.append(row)
    return result


def arrow_supports(mask,terms,group):
    edges={e for i,e in enumerate(EDGES) if mask>>i&1}
    stabilizer=[p for p in group if {tuple(sorted((p[a],p[b]))) for a,b in edges}==edges]
    eligible=[[(arrows,unit) for binary,arrows,unit in row if binary&mask==binary] for row in terms]
    result=[]
    for pattern in range(1,1<<len(ARROWS)):
        graph=tuple(e for i,e in enumerate(ARROWS) if pattern>>i&1)
        if min(len({e[side] for e in graph}) for side in (0,1))<2:
            continue
        if any(tuple(sorted((p[a],p[b]) for a,b in graph))<graph for p in stabilizer):
            continue
        if any([unit for arrows,unit in row if arrows&pattern==arrows]==[True] for row in eligible):
            continue
        result.append(graph)
    return sorted(result,key=lambda g:(len(g),g))


def strip_units(expr,units):
    numerator=sp.cancel(expr).as_numer_denom()[0]
    if not numerator:
        return sp.S.Zero
    variables=sorted(numerator.free_symbols,key=str)
    if not variables:
        return sp.S.One
    poly=sp.Poly(numerator,*variables,domain=sp.QQ)
    for unit in sorted(units,key=str):
        if not unit.free_symbols<=set(variables):
            continue
        divisor=sp.Poly(unit,*variables,domain=sp.QQ)
        while True:
            quotient,remainder=poly.div(divisor)
            if remainder:
                break
            poly=quotient
    return poly.monic().clear_denoms()[1].as_expr()


def solve_binomial_diagonals(diagonals,arrows,units):
    solutions={}
    remaining=list(arrows)
    while True:
        choices=[]
        for eq in diagonals:
            numerator=sp.cancel(eq).as_numer_denom()[0].expand()
            for var in remaining:
                coefficient=numerator.coeff(var)
                if coefficient==0 or sp.degree(numerator,var)!=1 or strip_units(coefficient,units)!=1:
                    continue
                value=sp.factor(-(numerator-var*coefficient)/coefficient)
                if value and strip_units(value,units)==1:
                    choices.append((sp.count_ops(value),str(var),var,value))
        if not choices:
            return solutions
        _,_,var,value=min(choices,key=lambda choice:choice[:2])
        remaining.remove(var)
        solutions={key:sp.factor(expr.subs(var,value)) for key,expr in solutions.items()}
        solutions[var]=value
        diagonals=[eq.subs(var,value) for eq in diagonals]


def normalized_system(equations,units,mask,graph,use_diagonals):
    tree=forest(graph)
    fixed={arrow(e):int(e in tree) for e in ARROWS if e not in graph or e in tree}
    fixed.update({U[i]:0 for i in range(6) if not mask>>i&1})
    arrows=[arrow(e) for e in graph if e not in tree]
    free=[U[i] for i in range(6) if mask>>i&1]+arrows
    nonzero=units|set(free)
    polys=[eq.xreplace(fixed) for eq in equations]
    solutions={}
    if use_diagonals:
        diagonals=[polys[7*i] for i in range(6) if not mask>>i&1]
        solutions=solve_binomial_diagonals(diagonals,arrows,nonzero)
    reduced=[]
    for poly in polys:
        value=strip_units(poly.xreplace(solutions),nonzero)
        if value==1:
            return free,[1]
        if value and value not in reduced:
            reduced.append(value)
    return [var for var in free if var not in solutions],reduced


def eliminate_unit_pivots(free,equations,steps):
    """Take necessary consequences on the open set, in exact rational polynomials."""
    names=list(map(str,free+list(Q)+[Z,W]))
    ring=fmpq_mpoly_ctx.get(names)
    variables=ring.gens()
    one=ring.constant(1)
    zero=ring.constant(0)

    def convert(expr):
        return fmpq_mpoly(str(expr).replace('**','^'),ring)

    def monic(poly):
        return poly/poly.leading_coefficient() if poly else poly

    def strip(poly,denominators):
        while poly:
            common=poly.gcd(denominators)
            if common.is_constant():
                return monic(poly)
            poly=poly/common
        return poly

    def coefficients(poly,index):
        parts=[{} for _ in range(poly.degrees()[index]+1)]
        for powers,scalar in poly.terms():
            exponent=list(powers)
            degree=exponent[index]
            exponent[index]=0
            parts[degree][tuple(exponent)]=scalar
        return [ring.from_dict(part) for part in parts]

    units=[convert(f) for f in [*free,*OPEN]]
    polys=[convert(f) for f in equations]
    remaining=names[:-2]
    for row,name in steps:
        index=names.index(name)
        constant,linear=coefficients(polys[row],index)
        assert linear and strip(linear,prod(units,start=one))==one
        common=linear.gcd(constant)
        numerator=-constant/common
        denominator=linear/common
        if variables[index] in units:
            assert numerator
            units.extend(monic(f) for f,power in numerator.factor()[1])
        # Forgetting any other open condition involving this variable only enlarges the locus.
        units=[f for f in units if not f.degrees()[index]]
        factors=prod(units,start=one)
        reduced=[]
        seen=set()
        for poly in polys:
            if poly.degrees()[index]>0:
                parts=coefficients(poly,index)
                degree=len(parts)-1
                poly=sum((c*numerator**j*denominator**(degree-j) for j,c in enumerate(parts) if c),zero)
            value=strip(poly,factors)
            if value and str(value) not in seen:
                seen.add(str(value))
                reduced.append(value)
        polys=reduced
        remaining.remove(name)
    return names,remaining,units,polys


def spectral_minors(free,equations,steps,targets=(1,)):
    names,remaining,units,polys=eliminate_unit_pivots(free,equations,steps)
    indices=[names.index(v) for v in remaining]
    base_ring=fmpq_mpoly_ctx.get(['z','w'])
    zero=base_ring.constant(0)
    rows=[]
    base=[]
    origin=[]

    def add_base(poly):
        discriminant=fmpq_mpoly(str(sp.prod(OPEN)).replace('**','^'),base_ring)
        while poly:
            divisor=poly.gcd(discriminant)
            if divisor.is_constant():
                poly=poly/poly.leading_coefficient()
                if poly not in base:
                    base.append(poly)
                break
            poly=poly/divisor

    for poly in polys:
        groups={}
        for powers,coeff in poly.terms():
            pattern=tuple(powers[i] for i in indices)
            groups.setdefault(pattern,{})[powers[-2:]]=coeff
        if (0,)*len(indices) in groups:
            origin.append(str(base_ring.from_dict(groups[(0,)*len(indices)])))
        if all(sum(key)==0 for key in groups):
            add_base(base_ring.from_dict(next(iter(groups.values()))))
        if all(sum(key)==1 for key in groups):
            rows.append([base_ring.from_dict(groups.get(tuple(int(k==j) for k in range(len(indices))),{}))
                         for j in range(len(indices))])

    def determinant(matrix):
        if len(matrix)==1:
            return matrix[0][0]
        return sum(((-1)**j*c*determinant([r[:j]+r[j+1:] for r in matrix[1:]])
                    for j,c in enumerate(matrix[0]) if c),zero)

    if len(rows)>=len(indices):
        if not any(all(any(powers[i] for i in indices) for powers,c in unit.terms()) for unit in units):
            iv=sp.Symbol('iv')
            run_singular([Z,W,iv],origin+[iv*sp.prod(OPEN)-1],[1])
        for square in combinations(rows,len(indices)):
            add_base(determinant(square))
    auxiliary=sp.Symbol('iv')
    # Only a subset of necessary equations is needed to certify the contradiction.
    shortest=sorted(base,key=len)[:8]
    constraints=[sp.Poly(sp.sympify(str(p)),Z,W).clear_denoms()[1].as_expr() for p in shortest]
    run_singular([Z,W,auxiliary],constraints+[auxiliary*sp.prod(OPEN)-1],targets)
    return names,remaining,units,polys


DENSE_ONE_STEPS=(
    [(11,'t12'),(23,'t13'),(17,'q0'),(10,'t20'),(10,'t23'),(1,'u01')],
    [(16,'t12'),(15,'t23'),(10,'t32'),(8,'t13'),(3,'q0'),(5,'u01')],
    [(25,'t13'),(20,'t23'),(2,'u01'),(26,'q0'),(7,'t30')],
)


def survivors():
    return (((0,2),(1,3)),((0,2),(0,3),(1,2)),((0,2),(0,3),(1,2),(1,3)))


def finite_supports():
    iv=sp.Symbol('iv')
    for central in (True,False):
        roots,units,group,eqs=spectrum(central)
        terms=spectral_terms(eqs,units)
        for edge in ((0,1) if central else (0,)):
            graphs=arrow_supports(1<<edge,terms,group)
            assert len(graphs)==((41,40)[edge] if central else 25)
            for index,graph in enumerate(graphs):
                free,reduced=normalized_system(eqs,units,1<<edge,graph,not central and len(graph)>=9)
                known=central and edge==0 and graph in survivors()
                if reduced==[1]:
                    assert not known
                    continue
                if not central and len(graph)>=9:
                    assert 22<=index<=24
                    spectral_minors(free,reduced,DENSE_ONE_STEPS[index-22])
                    continue
                reduced.append(iv*sp.prod(units)*sp.prod(free)-1)
                targets=[1]
                if known:
                    targets=[Q[0]-Q[1]-Q[2],Z*Q[2]-(Z-1)*Q[1],Q[1]**2-Z**2]
                    targets.append({2:U[0]*Q[2]-1,3:U[0]*Q[1]-1,
                                    4:U[0]*Z*(Z-1)-arrow((1,3))*Q[1]-Q[2]}[len(graph)])
                run_singular(free+list(Q)+([Z] if central else [Z,W])+[iv],reduced,targets)


def relations(roots,gram):
    def sym(a,b,c,d):
        if a==b or c==d:
            return 0
        return gram[EDGES.index(tuple(sorted((a,b)))),EDGES.index(tuple(sorted((c,d))))]

    def word(a,b,c,d):
        odd=sp.LeviCivita(a,b,c,d)*(roots[a]-roots[b]+roots[c]-roots[d])
        return sym(a,b,c,d)+sym(a,d,b,c)-sym(a,c,b,d)+odd

    return sp.Matrix(16,6,lambda row,col:sp.factor(
        word(row//4,row%4,*EDGES[col])+word(row//4,row%4,*reversed(EDGES[col]))))


def degree_three():
    roots=(0,1,Z,1-Z)
    names,G,O,C=native_blocks(roots)
    v=sp.Symbol('v')
    field=FractionField([Z,v])
    for graph in survivors():
        for sign in (-1,1):
            sub={sp.Symbol(n):0 for n in names}
            sub.update({arrow(e):1 for e in graph})
            if len(graph)==4:
                sub[arrow((1,3))]=v
            val={2:sign/(Z-1),3:sign/Z,4:sign*(Z*v+Z-1)/(Z*(Z-1))}[len(graph)]
            sub.update({U[0]:val,Q[0]:sign*(2*Z-1),Q[1]:sign*Z,Q[2]:sign*(Z-1)})
            gram=G.xreplace(sub)
            assert (gram*O.inv().T*C.xreplace(sub)-O).applyfunc(sp.cancel).is_zero_matrix
            matrix=relations(roots,gram)
            data=[[(row//4,row%4,field.from_sympy(matrix[row,col])) for row in range(16) if matrix[row,col]]
                  for col in range(6)]
            assert hilbert(data,field,3)[0]==[1,4,10,22]


if __name__=='__main__':
    finite_supports()
    degree_three()
    print("PASS: all spectra with a single binary coefficient and nonempty ternary support are nonregular")
