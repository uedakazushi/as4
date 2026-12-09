#!/usr/bin/env python3
"""True unrestricted h=0 incidence, rational graph and all exceptional parent divisors."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations

from flint import fmpq_mpoly_ctx

from verify_first_I_ex277_other_nil_phase_units import (
    A, C, CONTEXT, CYCLIC, ONE, PINS, ROOT, ZERO, archive, cyclic_entry, dot, imaginary, k, n, u,
)
from verify_first_I_ex279_two_nil_incidence import PHYSICAL, PHYSICAL_HASH, phase_columns
from verify_first_I_ex280_intersecting_nil_parents import second_incidence

PARENT_GATE = n*A*(u-A)+(u**2-1)*A*C+u*A**3-1
BASE = [u,A,k,k-1,k+1,u-1,u+1,u**2+1,PARENT_GATE]


def strip(value, gates):
    """Remove precisely the factors common with the specified localized elements."""
    assert value
    for gate in gates:
        common = value.gcd(gate)
        while not common.is_constant():
            value = value//common
            common = value.gcd(gate)
    return value


def necessary_rows():
    s, r, ell = u**2, u*A, 1+u*(A+C)
    large_gate = (s-r)*(n*r-r**2-r-1)+r*(s-1)*ell
    assert large_gate == s*PARENT_GATE
    d0 = r**2*(s-1)*(k**2-1)
    secondary = [
        [A*d0,ZERO,A*(-n*r**2*s+n*r*s+r**3-s**2)*(k**2-1),d0],
        [ZERO,ZERO,-2*A*k*large_gate*r,ZERO]
    ]
    parents = phase_columns()
    phases = [[dot(row,v) for row in parents] for v in [
        [-s*(r+1),r*(s**2-1),ZERO,ZERO],[-r*(r+s),-r*(s**2-1),ZERO,2*r*(s**2-1)]
    ]]
    source = archive(CYCLIC)["fresh_original_global_cyclic_twelve_source"]
    frame = [[cyclic_entry(cell) for cell in row] for row in source["actual_original_F"]]
    source_pairs = [[cyclic_entry(cell) for cell in row]
                    for row in source["actual_original_twelve_C_source"]]
    matrices = []
    for vec in phases:
        matrix = [[ZERO]*12 for _ in range(12)]
        for (a,b),row in zip(combinations(range(12),2),source_pairs):
            matrix[a][b] = dot(row,vec)
            matrix[b][a] = -matrix[a][b]
        matrices.append(matrix)
    nil = (ZERO,ONE,-u,ZERO)
    words = []
    for point in secondary:
        coefficients = [((1+k)-imaginary*(1-k))*nil[a]*point[b]
                        - ((1+k)+imaginary*(1-k))*point[a]*nil[b]
                        for a in range(4) for b in range(4)]
        words.append([dot(coefficients,col) for col in zip(*frame)])
    originals = [[dot(matrices[0][i],words[0]),
                  dot(matrices[1][i],words[0])+dot(matrices[0][i],words[1]),
                  dot(matrices[1][i],words[1])] for i in (0,1,6,8)]
    assert originals[:2] == second_incidence()
    basic = imaginary*(u**2+1)*A**2*(u**2-1)**2*u**5
    first = basic*(k**2-1)*A*(u**2-1)*u**2
    scales = [first,basic*(u**2-1),first,basic]
    normalized = []
    for row,scale in zip(originals,scales):
        assert all(not v%scale for v in row)
        normalized.append([v//scale for v in row])
    return normalized


def check_short_rows(rows):
    r = u*A
    X = (u-A)*(n*r-u**2-r-A**2)
    V = (r-1)*(n*r-r**2-r-1)
    e = PARENT_GATE
    assert rows[0] == [
        4*(k**2-1)*(k**2*u*e+X),
        -4*k*A*((k**2+1)*(u**2+1)*e+(1-k**2)*V),
        8*k**2*u*A**2*e
    ]
    assert rows[2] == [
        -2*(k**2-1)*((k**2+k+1)*u*e-k*X),
        -2*A*((k**2+1)*(u**2+1)*e+(2*k**3+3*k**2+2*k+1)*V),
        -4*k*u*A**2*e
    ]


G = fmpq_mpoly_ctx.get(("u","A","k","t"))
U, a, K, t = G.gens()
identity = G.constant(1)


def fraction(num, den=identity):
    common = (num*identity).gcd(den)
    return num*identity//common, den//common


def multiply(x,y):
    return fraction(x[0]*y[0],x[1]*y[1])


def add(x,y):
    return fraction(x[0]*y[1]+y[0]*x[1],x[1]*y[1])


def neg(x):
    return -x[0],x[1]


def graph():
    r = U*a
    det = (K**2-1)*(K**2+1)*(K+1)**2*U*t
    left0 = [(K**2-1)*U, K*(K**2-1)*t]
    left6 = [-K*(K**2-1)*U, (2*K**3+3*K**2+2*K+1)*t]
    constant0 = U*(K**2-1)*K**2-K*t*(K**2+1)*(U**2+1)+2*K**2*U*t**2
    constant6 = U*(K**2-1)*(K**2+K+1)+t*(K**2+1)*(U**2+1)+2*K*U*t**2
    assert left0[0]*left6[1]-left0[1]*left6[0] == det
    x = fraction(left0[1]*constant6-left6[1]*constant0,det)
    b = fraction(left6[0]*constant0-left0[0]*constant6,det)
    delta = add(multiply(fraction((r-1)*U),x),neg(multiply(fraction(U-a),b)))
    e = multiply(fraction((U**2-1)*(a**2-1)*(U-a)*(r-1)),delta[::-1])
    m = multiply(b,multiply(e,fraction(identity,r-1)))
    nn = multiply(add(m,fraction(r**2+r+1)),fraction(identity,r))
    cc = multiply(add(add(e,neg(multiply(nn,fraction(a*(U-a))))),fraction(1-U*a**3)),
                  fraction(identity,(U**2-1)*a))
    return nn,cc,delta


def generic(rows):
    nn,cc,delta = graph()
    gates = [U,a,t,K,K-1,K+1,K**2+1,U-1,U+1,U**2+1,a-1,a+1,U-a,U*a-1,delta[0]]
    primitive = []
    for index in (1,3):
        row = rows[index]
        ds = max(v.degrees()[0] for v in row)
        dc = max(v.degrees()[3] for v in row)

        @lru_cache(None)
        def monomial(e_n,e_u,e_a,e_c,e_k):
            return (nn[0]**e_n*nn[1]**(ds-e_n)*cc[0]**e_c*cc[1]**(dc-e_c)
                    *U**e_u*a**e_a*K**e_k)

        value = G.constant(0)
        for j,poly in enumerate(row):
            assert all(m[-1] == 0 for m in poly.to_dict())
            component = sum((co*monomial(*m[:5]) for m,co in poly.to_dict().items()),G.constant(0))
            value += component*t**j*a**(2-j)
        assert len(value) < 20000
        primitive.append(strip(value,gates))
    assert [x.degrees() for x in primitive] == [(6,4,7,4),(8,4,10,5)]
    assert [len(x) for x in primitive] == [234,442]
    assert primitive[0].gcd(primitive[1]).is_constant()


def substitute(poly, variable, num, den=ONE):
    degree = poly.degrees()[variable]
    return sum((CONTEXT.from_dict({m[:variable]+(0,)+m[variable+1:]:c})*num**m[variable]
                *den**(degree-m[variable]) for m,c in poly.to_dict().items()),ZERO)


def boundaries(rows):
    x,y,_,z = rows
    c = [x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]
    first = strip(c[1]**2-c[0]*c[2],BASE)
    second = strip(dot(c,z),BASE)
    for val,den in ((u,ONE),(ONE,u),(ONE,ONE),(-ONE,ONE)):
        gates = [substitute(w,2,val,den) for w in BASE]
        pair = [strip(substitute(w,2,val,den),gates) for w in (first,second)]
        assert pair[0].gcd(pair[1]).is_constant()
    modulus = k**2+1
    pair = []
    for w in (first,second):
        w = strip(w%modulus,BASE)
        norm = w*substitute(w,4,-k)%modulus
        assert not norm.degrees()[4]
        pair.append(norm)
    assert pair[0].gcd(pair[1]).is_constant()


if __name__ == "__main__":
    assert sha256((ROOT/PHYSICAL).read_bytes()).hexdigest() == PHYSICAL_HASH
    assert sha256((ROOT/CYCLIC).read_bytes()).hexdigest() == PINS[CYCLIC]
    rows = necessary_rows()
    check_short_rows(rows)
    generic(rows)
    boundaries(rows)
    print("PASS. Unrestricted common-line locus has dimension at most two, all exceptional divisors included.")
