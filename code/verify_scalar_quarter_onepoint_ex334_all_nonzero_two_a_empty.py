"""Two affine incidence projections of all six original quadrics on the 26 residual charts."""
from itertools import product

import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.groebnertools import _buchberger
from sympy.polys.orderings import ProductOrder, grevlex
from sympy.polys.rings import ring

from scalar_quarter_onepoint_ex332_full_ratio_chart import equations, g

t = sp.Symbol('t')
a,b,c,d = sp.symbols('a b c d')
i = sp.I
moduli = {
    'zero': t, 'minus': t+1, 'plus': t-1, 'imaginary': t+i, 'square': t**2-i,
    'quadratic': 2*t**2-3*t+2, 'quartic': 2*t**4-4*t**3+5*t**2-4*t+2,
    'cubic_plus': 2*t**3+(-1+i)*t**2+(-1-i)*t+2,
    'cubic_minus': 2*t**3+(-1-i)*t**2+(-1+i)*t+2,
}


def phase_chart(label, beta, scale):
    modulus = sp.Poly(moduli[label],t,domain=sp.QQ_I).monic()
    assert modulus.is_irreducible
    field = MonogenicFiniteExtension(modulus)
    # The quotient is a field. Exact division uses the inverse modulo the modulus.
    field.quo = field.exquo = lambda left,right: left/right
    rows,forms = equations(t)
    normalization = {g('012'): 0, g('112'): beta}
    if label!='minus':
        normalization[g('002')] = 0
    if beta:
        normalization[g('120')] = scale
        if label!='plus':
            normalization[g('102')] = 0
    else:
        normalization[g('102')] = scale
    variables = sorted(set().union(*(q.free_symbols for q in list(rows.values())+forms))
                       - {a,b,c,d,t} - set(normalization),key=str)
    names = variables+[a,b,c,d]
    polynomials,*generators = ring(list(map(str,names)),field)
    phases = generators[:-4]

    def native(q):
        return polynomials.from_dict({exponent:field.from_sympy(coefficient)
               for exponent,coefficient in sp.Poly(q.subs(normalization),*names).terms()})

    rows = {word:native(q) for word,q in rows.items()}
    forms = [native(q) for q in forms]
    while True:
        options = []
        for word,q in rows.items():
            for v in phases:
                pivot = q.coeff(v)
                if pivot and q.diff(v)==polynomials.ground_new(pivot):
                    options.append((str(v)[0]!='h',len(q),str(v),word))
        if not options:
            break
        _,_,name,word = min(options)
        v = generators[names.index(sp.Symbol(name))]
        q = rows[word]
        pivot = q.coeff(v)
        value = -(q-v*pivot)*polynomials.ground_new(field.one/pivot)
        rows = {w:p.compose(v,value) for w,p in rows.items()}
        forms = [p.compose(v,value) for p in forms]
        phases.remove(v)
    return polynomials,phases,[q for q in rows.values() if q],forms


def verify_chart(label, beta, scale):
    parent,phases,rows,forms = phase_chart(label,beta,scale)
    A,B,C,D = parent.gens[-4:]
    if not phases:
        phases = [parent.gens[0]]  # An unused coordinate gives a polynomial-ring model of the field.
    def project(q,target,order):
        ix = [parent.gens.index(v) for v in order]
        assert all(sum(m)==sum(m[j] for j in ix) for m in q)
        return target.from_dict({tuple(m[j] for j in ix):cf for m,cf in q.items()})

    base,*_ = ring(list(map(str,phases)),parent.domain,grevlex)
    base_basis = _buchberger([project(q,base,phases) for q in rows],base)
    projections = []
    for on_b in (True, False):
        leading = [C,D] if on_b else [D]
        n = len(leading)
        order = ProductOrder((grevlex,lambda m:m[:n]),(grevlex,lambda m:m[n:]))
        big,*_ = ring(list(map(str,leading+phases)),parent.domain,order)
        chart = [(B,parent.one)] if on_b else [(B,parent.zero),(C,parent.one)]
        restricted = [p.compose(chart) for p in forms]
        value = restricted[4].compose(A,parent.zero) if on_b else -restricted[3].compose(A,parent.zero)
        lifted = [p.compose(A,value) for p in restricted]
        assert not lifted[4 if on_b else 3]
        source = [project(q,big,leading+phases) for q in rows+lifted if q]
        coefficient_ideal = []
        for q in _buchberger(source,big):
            if not any(sum(m[:n]) for m in q):
                projected = base.from_dict({m[n:]:cf for m,cf in q.items()})
                remainder = projected.rem(base_basis) if base_basis else projected
                if remainder:
                    coefficient_ideal.append(remainder)
        projections.append(coefficient_ideal)
    for p,q in product(*projections):
        assert not (p*q).rem(base_basis)
    return tuple(map(len,projections))


if __name__=='__main__':
    for label in moduli:
        for scale in (0,1):
            verify_chart(label,1,scale)
    for label in ('square','minus','plus','imaginary'):
        for scale in (0,1):
            verify_chart(label,0,scale)
    print('PASS. All 26 remaining phase charts force a second base point of the original six quadrics.')
