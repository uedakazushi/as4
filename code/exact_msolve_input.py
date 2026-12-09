"""Serialize exact expanded integer polynomial equations for msolve 0.7.5.

Its input parser silently mishandles products containing parentheses, and
fractional coefficients over finite fields. Clear only nonzero constant
rational denominators; reject nonpolynomial expressions and invalid reductions.
"""
from pathlib import Path
import re
import sympy as s


def write_msolve_input(path, variables, polynomials, characteristic=0):
    variables=tuple(variables)
    assert variables and len(set(variables))==len(variables)
    names=tuple(map(str,variables))
    assert all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',q)for q in names)
    assert characteristic==0 or s.isprime(characteristic)
    lines=[]
    for expression in polynomials:
        if hasattr(expression,'as_expr'):
            expression=expression.as_expr()
        expression=s.sympify(expression)
        assert not expression.atoms(s.Float),'Floating-pointcoefficientsarenotexactinputs'
        polynomial=s.Poly(s.expand(expression),*variables,domain=s.QQ)
        if not polynomial:
            continue
        denominator,cleared=polynomial.clear_denoms()
        assert not characteristic or int(denominator)%characteristic
        pieces=[]
        for monomial,coefficient in cleared.terms():
            assert coefficient.q==1
            coefficient=int(coefficient)
            sign='-'if coefficient<0 else'+'
            term=str(abs(coefficient))
            for name,power in zip(names,monomial):
                if power:
                    term+='*'+name+('^'+str(power)if power!=1 else'')
            pieces.append((sign,term))
        text=''.join((''if j==0 and sign=='+'else sign)+term
                     for j,(sign,term)in enumerate(pieces))
        assert not any(q in text for q in('(',')','/',' '))
        reconstructed=s.Poly(s.sympify(text.replace('^','**'),locals=dict(zip(names,variables))),*variables,domain=s.QQ)
        assert reconstructed==cleared
        lines.append(text)
    assert lines,'At least one nonzero polynomial equation is required'
    Path(path).write_text(','.join(names)+'\n'+str(characteristic)+'\n'+',\n'.join(lines)+'\n')
    return {'equations':len(lines),'variables':names,'characteristic':characteristic,
            'serialization':'Expandedintegercoefficients;everypolynomialindependentlyroundtripped'}


def parse_expanded_integer_polynomial(text,names):
    """Parse the deliberately narrow flat grammar without evaluating expressions."""
    names=tuple(map(str,names));lookup={name:j for j,name in enumerate(names)}
    text=''.join(text.split())
    assert text and not any(c in text for c in '()/')
    pieces=re.findall(r'[+-]?[^+-]+',text)
    assert ''.join(pieces)==text
    output={}
    for piece in pieces:
        sign=-1 if piece.startswith('-') else 1
        body=piece[1:] if piece[0] in '+-' else piece
        coefficient=sign;mon=[0]*len(names)
        for factor in body.split('*'):
            if factor.isdigit():coefficient*=int(factor);continue
            match=re.fullmatch(r'([A-Za-z][A-Za-z0-9_]*)(?:\^([0-9]+))?',factor)
            assert match and match[1] in lookup,('Invalid expanded integer term',factor)
            exponent=int(match[2] or 1);mon[lookup[match[1]]]+=exponent
        mon=tuple(mon);output[mon]=output.get(mon,0)+coefficient
    return {mon:co for mon,co in output.items() if co}


def write_native_msolve_input(path,variables,polynomials,characteristic=0):
    """Serialize native QQ coefficient dictionaries with an independent flat round trip.

    This avoids constructing and reparsing huge symbolic Add trees. Only nonzero
    constant rational denominators are cleared, exactly as in write_msolve_input.
    """
    import math
    names=tuple(map(str,variables));assert names and len(set(names))==len(names)
    assert all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*',q) for q in names)
    assert characteristic==0 or s.isprime(characteristic)
    lines=[]
    for polynomial in polynomials:
        original=polynomial.to_dict()
        if not original:continue
        denominator=1
        for mon,co in original.items():
            assert len(mon)==len(names) and all(int(e)==e and e>=0 for e in mon)
            denominator=math.lcm(denominator,int(co.denominator))
        assert not characteristic or denominator%characteristic
        cleared={tuple(map(int,mon)):int(co.numerator)*(denominator//int(co.denominator)) for mon,co in original.items()}
        pieces=[]
        for mon,co in sorted(cleared.items(),reverse=True):
            term=str(abs(co))
            for name,exponent in zip(names,mon):
                if exponent:term+='*'+name+('^'+str(exponent) if exponent!=1 else '')
            pieces.append(('-' if co<0 else '+',term))
        text=''.join(('' if j==0 and sign=='+' else sign)+term for j,(sign,term) in enumerate(pieces))
        assert parse_expanded_integer_polynomial(text,names)==cleared
        lines.append(text)
    assert lines
    Path(path).write_text(','.join(names)+'\n'+str(characteristic)+'\n'+',\n'.join(lines)+'\n')
    return {'equations':len(lines),'variables':names,'characteristic':characteristic,
            'serialization':'Native rational coefficients;only constant denominators cleared;every expanded integer equation independently flat-roundtripped'}
