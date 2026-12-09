"""Strict primitive fixed-projection Pfaffian charts over Q, with integer input."""
from itertools import combinations
import sympy as s
from scalar_quarter_nonreduced_211_cas import replay

def necessary_chart(data, substitutions, targets, name, subdir, marker, unit=False, timeout=60, extra_equations=()):
    base = data['polynomial_ring']; symbols = data['symbols']; h = s.Symbol('h')
    substitutions = {j: s.sympify(co) for j, co in substitutions.items()}
    def sub(pp):
        for j, co in substitutions.items(): pp = pp.compose(base.gens[j], base.from_expr(co))
        return pp
    polynomials = {}
    for indices in combinations(range(12), 8):
        pp = sub(data['pfaffian_function'](indices))
        if pp:
            pp = pp.monic(); polynomials[tuple(pp.terms())] = pp
    pf = sub(base.from_expr(data['SS_Pfaffian'])).as_expr()
    variables = [x for j, x in enumerate(symbols) if j not in substitutions] + [h]
    replacement = {symbols[j]: co for j, co in substitutions.items()}
    def fmt(expr):
        expr = s.sympify(expr).subs(replacement, simultaneous=True)
        return s.sstr(s.Poly(expr, *variables, domain=s.QQ).clear_denoms()[1].as_expr()).replace('**', '^')
    script = 'ring r=0,(' + ','.join(map(str, variables)) + '),dp;\n'
    script += 'ideal I=' + ','.join(fmt(pp.as_expr()) for pp in polynomials.values()) + ',' + fmt(h*pf-1)
    script += ''.join(',' + fmt(expr) for expr in extra_equations) + ';\n'
    script += 'ideal G=slimgb(I);if(reduce(poly(1),G)!=' + ('0' if unit else '1') + '){ERROR("Unit control");}\n'
    if targets:
        script += 'ideal TARGET=' + ','.join(fmt(t) for t in targets) + ';\n'
        script += 'ideal RT=reduce(TARGET,G);for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Necessary target");}}\n'
    script += 'ideal RI=reduce(I,G);for(int k=1;k<=ncols(RI);k++){if(RI[k]!=0){ERROR("Original equation");}}\n'
    script += 'print("' + marker + '");quit;\n'
    record = replay(script, name, subdir, marker, timeout=timeout)
    record.update({'primitive_quartic_count': len(polynomials), 'unit': unit,
                   'substitutions': {str(j): str(co) for j, co in substitutions.items()},
                   'necessary_targets': list(map(str, targets))})
    return record
