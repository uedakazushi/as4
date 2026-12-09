"""Strict global QQ Schur charts of a uniform scalar-quarter cyclic kernel.

Only the caller's explicitly inverted parameter monomials are cleared. Raw
bordered Pfaffians are retained; no parameter leading coefficient is divided.
"""
from functools import lru_cache
from itertools import combinations
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay

def prepare_schur(data):
    parameters=tuple(data['parameters']);n=data['kernel'].cols
    field=s.QQ.frac_field(*parameters);symbols=s.symbols('v:'+str(n));base,*v=ring(symbols,field)
    C=[[base.zero for j in range(12)] for k in range(12)]
    for row,(j,k) in enumerate(PAIRS):
        value=sum((field.from_sympy(data['kernel'][row,col])*v[col] for col in range(n)),base.zero)
        C[j][k]=value;C[k][j]=-value
    @lru_cache(None)
    def pf(indices):
        if not indices:return base.one
        return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:]) for j in range(1,len(indices))),base.zero)
    return {'parameters':parameters,'inverted_parameters':tuple(data['inverted_parameters']),
            'symbols':symbols,'polynomial_ring':base,'SS':pf(tuple(range(6))),
            'borders':[pf(tuple(range(6))+(j,k)) for j,k in combinations(range(6,12),2)]}

def global_unit_chart(prepared,name,subdir,marker,coordinate_substitutions=None,timeout=180,additional_equations=()):
    parameters=prepared['parameters'];units=prepared['inverted_parameters'];symbols=prepared['symbols']
    base=prepared['polynomial_ring'];h=s.Symbol('h');sub=dict(coordinate_substitutions or {})
    assert all(value in [0,1] for value in sub.values())
    variables=[v for j,v in enumerate(symbols) if j not in sub]+list(parameters)+[h]
    allowed={parameters.index(p) for p in units}
    def compose(pp):
        for j,value in sub.items():pp=pp.compose(base.gens[j],base(value))
        return pp
    def clear(expr):
        numerator,denominator=s.fraction(s.cancel(expr))
        den=s.Poly(denominator,*parameters,domain=s.QQ)
        assert den.is_monomial
        assert all(not exponent or j in allowed for j,exponent in enumerate(den.monoms()[0]))
        return s.Poly(numerator,*variables,domain=s.QQ).clear_denoms()[1].as_expr()
    def fmt(expr):return s.sstr(clear(expr)).replace('**','^')
    borders=[compose(pp) for pp in prepared['borders']];ssnum=clear(compose(prepared['SS']).as_expr())
    unit=s.prod(units)
    equations=[fmt(pp.as_expr()) for pp in borders if pp]
    equations.extend(additional_equations)
    equations.append(fmt(h*unit*ssnum-1))
    script='ring r=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(equations)+';\n'
    script+='ideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("'+marker+'");quit;\n'
    record=replay(script,name,subdir,marker,timeout=timeout)
    record.update({'coordinate_substitutions':{str(j):value for j,value in sub.items()},
                   'parameter_units':list(map(str,units)),'raw_border_count':len(borders)})
    return record
