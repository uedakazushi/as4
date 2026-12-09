"""Exact word growth along the full double-cubic positive-positive locus."""
from math import prod

import sympy as s

from exact_gaussian_rational_function import GaussianRationalFunctionField
from verify_scalar_quarter_u111_positive_koszul import four_tensor


def echelon(rows,zero):
    pivots = {}
    for row in rows:
        row = {i:q for i,q in row.items() if q}
        while row:
            lead = min(row)
            if lead not in pivots:
                q = row[lead]
                pivots[lead] = {i:g/q for i,g in row.items()}
                break
            q = row[lead]
            for j,g in pivots[lead].items():
                value = row.get(j,zero)-q*g
                if value:
                    row[j] = value
                elif j in row:
                    del row[j]
    return list(pivots.values())


def verify():
    s0 = s.Symbol('s',real=True)
    field = GaussianRationalFunctionField(s0)
    u,I = field(s0),field(s.I)
    a = u**-4
    x = a+2*u**2
    t = (1-I)*(u**-2+u-u**-5)
    assert not t*t+(I-1)*a*(x-a)*t-I*(2*a**4-3*a**3*x+a*a*x*x+3*a-x)
    images = (t,I,a,x)
    def coefficient(q):
        return sum((field(b)*prod(h**degree for h,degree in zip(images,m))
                    for m,b in q.to_dict().items()),field.zero)
    relations = echelon(({j:coefficient(q) for j,q in enumerate(row) if q}
                         for row in four_tensor()),field.zero)
    assert len(relations)==6
    def shifted(degree):
        for position in range(degree-1):
            suffixes = 4**(degree-position-2)
            for left in range(4**position):
                for right in range(suffixes):
                    for row in relations:
                        yield {(16*left+j)*suffixes+right:q for j,q in row.items()}
    for degree,dimension in ((3,20),(4,37)):
        assert 4**degree-len(echelon(shifted(degree),field.zero))==dimension
    print('PASS: every U111 main (+,+) simple mark over a nonsquarefree cubic has degree-four dimension at least 37.')


if __name__=='__main__':
    verify()
