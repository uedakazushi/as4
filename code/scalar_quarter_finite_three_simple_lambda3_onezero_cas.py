"""Exact QQ clearing and primitive polynomial preparation for onezero charts."""
import math
import sympy as s
from flint import fmpq_mpoly_ctx,fmpq
from sympy.polys.rings import ring


def clear_chart(case,parameters,base_expression):
    """Clear only parameter denominators proven to be units on the chart."""
    R=case['ring'];K=R.domain;parameters=tuple(parameters)
    T,*_=ring(list(parameters)+list(R.symbols),s.QQ)
    denominator_records=[]
    if parameters:
        assert K==s.QQ.frac_field(*parameters)
        base=K.field.ring.from_expr(base_expression)
    def clear(poly):
        if not parameters:
            return T.from_dict(dict(poly)),T.one
        denominator=K.field.ring.one
        for co in poly.values():denominator=denominator.lcm(co.denom)
        residual=denominator
        while max(map(sum,residual.monoms()),default=0)>0:
            common=residual.gcd(base)
            assert max(map(sum,common.monoms()),default=0)>0,('Unexpectedparameterdenominator',str(residual))
            residual=residual.exquo(common)
        assert residual
        terms={}
        for monomial,co in poly.terms():
            numerator=co.numer*denominator.exquo(co.denom)
            for parmon,a in numerator.terms():terms[tuple(parmon)+tuple(monomial)]=a
        den_terms={tuple(mon)+(0,)*R.ngens:a for mon,a in denominator.terms()}
        denominator_records.append(s.sstr(denominator.as_expr()))
        return T.from_dict(terms),T.from_dict(den_terms)
    equations=[clear(q)[0]for q in case['constraints']if q]
    P,D=clear(case['P']);base_flat=T.from_expr(base_expression)
    return {'ring':T,'constraints':equations,'Pnum':P,'Pden':D,
            'base':base_flat,'denominators':denominator_records}


def flint_context(polynomial_ring):
    return fmpq_mpoly_ctx.get(tuple(map(str,polynomial_ring.symbols)),ordering='lex')


def flint_polynomial(poly,context):
    terms={}
    for monomial,a in poly.terms():
        co=s.QQ.to_sympy(a);terms[monomial]=fmpq(int(co.p),int(co.q))
    return context.from_dict(terms)


def integer_polynomial(poly):
    """Prefix integer coefficients avoid Singular fractional-power parsing."""
    coefficients=poly.to_dict().values()
    denominator=math.lcm(1,*[int(a.denominator)for a in coefficients])
    text=str(poly*denominator)
    assert '/'not in text and'('not in text and')'not in text
    return text,denominator


def unit_script(flat,marker):
    """Candidate-unit case; the inverse variable may absorb all unit scalars."""
    T=flat['ring'];ctx=flint_context(T)
    equations=[integer_polynomial(flint_polynomial(q,ctx))[0]for q in flat['constraints']if q]
    inverse=flint_polynomial(flat['Pnum']*flat['base'],ctx)
    text,_=integer_polynomial(inverse)
    names=list(map(str,T.symbols))+['zz']
    return('ring T=0,('+','.join(names)+'),dp;ideal J='+','.join(equations+['zz*('+text+')-1'])+
           ';ideal G=slimgb(J);if(reduce(poly(1),G)!=0){ERROR("Unitexpected");}print("'+marker+'");quit;')


def primitive_factor_chart(flat):
    """Divide necessary equations only by known nonzero chart/Pfaffian factors."""
    T=flat['ring'];ctx=flint_context(T);base=flint_polynomial(flat['base'],ctx)
    P=flint_polynomial(flat['Pnum'],ctx);removed_P=ctx.constant(1)
    while True:
        common=P.gcd(base)
        if common.total_degree()==0:break
        original=P;P=P//common;removed_P*=common;assert P*common==original
    coefficient,factors=P.factor();product=ctx.constant(coefficient)
    for factor,exponent in factors:product*=factor**exponent
    assert product==P
    known=P*base;equations=[];divisors=[]
    for polynomial in flat['constraints']:
        original=flint_polynomial(polynomial,ctx);q=original;removed=ctx.constant(1)
        while q:
            common=q.gcd(known)
            if common.total_degree()==0:break
            q=q//common;removed*=common
        assert q*removed==original;equations.append(q);divisors.append(str(removed))
    return {'context':ctx,'base':base,'P':P,'coefficient':coefficient,'factors':factors,
            'constraints':equations,'removed_divisors':divisors,'removed_Pbase_divisor':str(removed_P)}


def emit_fraction_field_poly(poly):
    """Singular QQ(parameters) syntax with every numeric coefficient typed."""
    K=poly.ring.domain;variables=poly.ring.symbols
    def parameter_polynomial(p):
        pieces=[]
        for monomial,a in p.terms():
            q=s.QQ.to_sympy(a);term='(number('+str(q.p)+')/number('+str(q.q)+'))'
            for var,power in zip(K.symbols,monomial):
                if power:term+='*'+str(var)+('^'+str(power)if power!=1 else'')
            pieces.append(term)
        return '+'.join(pieces)or'number(0)'
    terms=[]
    for monomial,co in poly.terms():
        term='(('+parameter_polynomial(co.numer)+')/('+parameter_polynomial(co.denom)+'))'
        for var,power in zip(variables,monomial):
            if power:term+='*'+str(var)+('^'+str(power)if power!=1 else'')
        terms.append(term)
    return '+'.join(terms)or'0'
