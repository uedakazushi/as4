"""Reconstruct the one-zero-low primitive Schur model and its cross kernel.

All computations use typed exact polynomial rings. The high-solved model is
valid for r!=1; the unsolved model remains available at r=1. Serialization
must use as_expr()/sstr(), never PolyElement.__str__ over a fraction field.
"""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
ROOT=Path(__file__).resolve().parents[1]
ODD=(2,3,4,5,7,8,9,10,13)
HIGH=(11,12,14)
IDS=(0,1,2,9)
REMAINING=(6,7,3,4,5,8,10,11)
_cache=[]


def build_onezero_model(D,normalized_r=None,solve_high=True):
    for old,rv,flag,result in _cache:
        if old is D and rv==normalized_r and flag==solve_high:
            return result
    v=D['symbols'];r=s.Symbol('r')if normalized_r is None else s.sympify(normalized_r)
    K=s.QQ.frac_field(r)if r.free_symbols else s.QQ
    free=[v[j]for j in ODD]+([]if solve_high else[v[j]for j in HIGH])
    R,*generators=ring(free,K)
    low={v[0]:0,v[1]:1,v[6]:r}
    loc=dict(zip(map(str,v),v))
    constraints={}
    for kind in('odd_quadratics','even_quadratics'):
        rec=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation'/f'{kind}.json').read_text())
        constraints[kind]=[D['ring'].from_expr(s.sympify(q,locals=loc))for q in rec['quadratic_polynomials']]
    values={0:R.zero,1:R.one,6:R(K.from_sympy(r))}
    values.update({int(str(var)[1:]):generator for var,generator in zip(free,generators)})
    determinant=None
    if solve_high:
        expressions=[s.expand(q.as_expr().subs(low))for q in constraints['even_quadratics']]
        high=[v[j]for j in HIGH]
        matrix=s.Matrix([[s.diff(q,x)for x in high]for q in expressions])
        assert all(not(q.free_symbols-set(r.free_symbols))for q in matrix)
        typed=DM.from_Matrix(matrix).convert_to(K);determinant=typed.det()
        assert not(determinant-K.from_sympy(-(r-1)**3/16))
        assert determinant,'Do not solve the high system on the r=1 stratum'
        inverse=typed.inv().to_list()
        rhs=[R.from_expr(-q.subs(dict.fromkeys(high,0)))for q in expressions]
        for row,idx in enumerate(HIGH):
            values[idx]=sum((R(inverse[row][col])*rhs[col]for col in range(3)),R.zero)
    def evaluate(poly):
        out=R.zero
        for monomial,coefficient in poly.terms():
            term=R(K.convert(coefficient,s.QQ))
            for idx,power in enumerate(monomial):
                if power:
                    term*=values[idx]**power
            out+=term
        return out
    C=[[evaluate(D['ring'].from_expr(q))for q in row]for row in D['matrix'].tolist()]
    pf4=C[0][1]*C[2][9]-C[0][2]*C[1][9]+C[0][9]*C[1][2]
    assert pf4==R(K.from_sympy(-r))
    A=DM([[C[j][k].get((0,)*len(free),K.zero)for k in IDS]for j in IDS],(4,4),K)
    inverse=A.inv().to_list()
    S=[[C[j][k]-sum((C[j][a]*R(inverse[ia][ib])*C[b][k]
                     for ia,a in enumerate(IDS)for ib,b in enumerate(IDS)),R.zero)
        for k in REMAINING]for j in REMAINING]
    assert not S[0][1]
    cross=[[S[a][j]for j in range(2,8)]for a in range(2)]
    assert all(max(map(sum,q.monoms()),default=0)<=1 for row in cross for q in row)
    if not solve_high:
        assert all(not any(m[len(ODD):])for row in cross for q in row for m in q.monoms())
    Q=[S[a][b]*S[c][d]-S[a][c]*S[b][d]+S[a][d]*S[b][c]
       for a,b,c,d in combinations(range(8),4)]
    Q.extend(evaluate(q)for q in constraints['odd_quadratics'])
    even=[evaluate(q)for q in constraints['even_quadratics']]
    if solve_high:
        assert all(not q for q in even)
    else:
        Q.extend(even)
    result={'field':K,'ring':R,'r':r,'variables':free,'values':values,
            'matrix':C,'Schur':S,'cross':cross,'constraints':Q,
            'P':evaluate(D['pfaffian']),'high_determinant':determinant}
    _cache.append((D,normalized_r,solve_high,result))
    return result


def cross_kernel_atlas(D):
    """Generic kernels and pointwise minors for the rank-one radical cross.

    Exceptional finite fibers (r,ell)=(1,-1),(-1,-1) must be recomputed.
    The source matrix is obtained before solving any high coefficients.
    """
    raw=build_onezero_model(D,solve_high=False)
    r=raw['r'];ell=s.Symbol('ell');v=D['symbols'];odd=[v[j]for j in ODD]
    cross=[[q.as_expr()for q in row]for row in raw['cross']]
    results={}
    for mode in('finite','plus','infinity'):
        slope=ell if mode=='finite'else r
        equations=cross[0]if mode=='infinity'else[s.expand(b-slope*a)for a,b in zip(*cross)]
        matrix=s.Matrix([[s.diff(q,x)for x in odd]for q in equations])
        field=s.QQ.frac_field(r,ell)if mode=='finite'else s.QQ.frac_field(r)
        typed=DM.from_Matrix(matrix).convert_to(field)
        echelon,pivots=typed.rref();assert len(pivots)==5
        em=echelon.to_Matrix();free=[j for j in range(9)if j not in pivots]
        images=s.Matrix([odd[j]if j in free else-sum(em[pivots.index(j),k]*odd[k]for k in free)for j in range(9)])
        assert(matrix*images).applyfunc(s.cancel)==s.zeros(6,1)
        minors=[]
        for rows in combinations(range(6),5):
            co=typed.extract(rows,pivots).det()
            minors.append((rows,co))
        if mode=='finite':
            expected=[(r-ell)**2*(ell+r)**2/(32*r),-(r-ell)**2*(ell*ell+r*r)*(r-1)/(32*r)]
            assert not(minors[0][1]-field.from_sympy(expected[0]))
            assert not(minors[2][1]-field.from_sympy(expected[1]))
        elif mode=='plus':
            assert all(not co for _,co in minors[:-1])
            assert not(minors[-1][1]-field.from_sympy(r**3*(r+1)/32))
        else:
            assert not(minors[0][1]-field.from_sympy(1/(128*r*r)))
        results[mode]={'field':field,'matrix':matrix,'typed_matrix':typed,
                       'pivots':pivots,'free':[odd[j]for j in free],
                       'images':dict(zip(odd,images)),'minors':minors}
    # Recompute the two rank-four corner kernels before taking a generic RREF.
    for rval in(1,-1):
        matrix=results['finite']['matrix'].subs({r:rval,ell:-1})
        em,pivots=DM.from_Matrix(matrix).convert_to(s.QQ).rref();assert len(pivots)==4
        em=em.to_Matrix();free=[j for j in range(9)if j not in pivots]
        images={odd[j]:odd[j]if j in free else-sum(em[pivots.index(j),k]*odd[k]for k in free)for j in range(9)}
        assert(matrix*s.Matrix([images[q]for q in odd])).applyfunc(s.expand)==s.zeros(6,1)
        results['corner_'+str(rval)]={'matrix':matrix,'pivots':pivots,
                                     'free':[odd[j]for j in free],'images':images}
    return results


def map_fraction_coefficients(oldfield,newfield,parameter_images):
    """Typed exact coefficient homomorphism; never substitute printed fractions."""
    cache={}
    def image(co):
        if co in cache:
            return cache[co]
        if oldfield in(s.QQ,s.QQ_I):
            result=newfield.convert(co,oldfield)
        else:
            def polynomial(p):
                result=newfield.zero
                for monomial,a in p.terms():
                    term=newfield.convert(a,oldfield.domain)
                    for var,power in zip(oldfield.symbols,monomial):
                        if power:
                            term*=parameter_images[var]**power
                    result+=term
                return result
            result=polynomial(co.numer)/polynomial(co.denom)
        cache[co]=result
        return result
    return image


def specialize_onezero_model(model,atlas_case,target_ring,parameter_images):
    """Restrict the reconstructed model to one exact cross-kernel chart.

    target_ring contains the free odd variables and, on F=0, three free high
    variables. parameter_images has typed target-field images for r and ell.
    """
    targetfield=target_ring.domain
    field=atlas_case.get('field',s.QQ)
    crossmap=map_fraction_coefficients(field,targetfield,parameter_images)
    free=atlas_case['free'];source,*_=ring(free,field)
    odd_images={}
    for var,expr in atlas_case['images'].items():
        p=source.from_expr(expr);out=target_ring.zero
        for monomial,co in p.terms():
            term=target_ring(crossmap(co))
            for x,power in zip(free,monomial):
                if power:
                    term*=target_ring.from_expr(x)**power
            out+=term
        odd_images[var]=out
    variables=model['variables'];images=[odd_images.get(var,target_ring.from_expr(var)if var in target_ring.symbols else None)for var in variables]
    assert all(co is not None for co in images)
    coefficient=map_fraction_coefficients(model['field'],targetfield,parameter_images)
    def polynomial(p):
        out=target_ring.zero
        for monomial,co in p.terms():
            term=target_ring(coefficient(co))
            for value,power in zip(images,monomial):
                if power:
                    term*=value**power
            out+=term
        return out
    return {'ring':target_ring,'constraints':[polynomial(q)for q in model['constraints']],
            'P':polynomial(model['P']),
            'values':{idx:polynomial(q)for idx,q in model['values'].items()}}
