"""Native normalized equations for the finite ordinary common horizontal x direction."""
from functools import cache
from itertools import product
from math import comb

import sympy as sp
from sympy.polys.domains import QQ_I
from sympy.polys.fields import field

from scalar_quarter_two_point_b2s_word_model import A,B,PAIR_WORDS,phases,word_model

I = sp.I
a,b,U,r,e = sp.symbols("a b U r e")
p = sp.symbols("p:12")
K,R,M = field("r,e",QQ_I)
J = K.from_expr(I)


@cache
def normalized_words():
    """X=x/t, Y=y/t, form t*Phi, with t=v4, U=1/t, A=t*a and B=1+t*b."""
    native = word_model("difference")
    result = {}
    for word, coefficient in native.items():
        terms = {}
        nxy = word.count("x")+word.count("y")
        for powers,scalar in sp.Poly(coefficient,A,B,*phases,extension=I).terms():
            if not scalar:
                continue
            a_power,b_old = powers[:2]
            j = powers[2:].index(1)
            old = PAIR_WORDS[j]
            for b_power in range(b_old+1):
                u_power = nxy-old.count("x")-old.count("y")-a_power-b_power
                exp = (a_power,b_power,u_power)+powers[2:]
                terms[exp] = terms.get(exp,0)+comb(b_old,b_power)*scalar
        terms = {m:sp.expand(z) for m,z in terms.items() if sp.expand(z)}
        assert all(m[2]>=0 for m in terms)
        result[word] = sp.Poly.from_dict(terms,(a,b,U)+p,extension=I).as_expr()
    return result


def directions():
    return (-a-b+(1-r*r)/e)/4,(-a+b-I*(1+r*r))/4


@cache
def phase_constraints():
    words = normalized_words()
    c,l = directions()
    known = {p[0]:0,p[1]:0,p[2]:-1,p[3]:-e,p[4]:1,p[5]:I*r**2,p[7]:r}
    rows = {}
    for mark, line, left, right in [("z",{"x":1,"w":l},1,r),("w",{"x":1,"z":c},r,I)]:
        for rest in map("".join,product("xyzw",repeat=2)):
            row = sum(val*(left*words[mark+j+rest]-right*words[j+mark+rest]) for j,val in line.items())
            rows[mark+rest] = row.xreplace(known).expand()
    pivot = {}
    m,target = sp.linear_eq_to_matrix([rows["wzy"],rows["zyw"]],[p[6],p[8]])
    assert sp.cancel(m.det()) in (2*I*r,-2*I*r,2*r,-2*r)
    for j,expr in zip([6,8],m.inv()*target):
        pivot[p[j]] = sp.cancel(expr)
    for j,key in [(11,"wxx"),(10,"wxy")]:
        row = rows[key].subs(pivot,simultaneous=True)
        coeff = sp.cancel(row.diff(p[j]))
        assert not sp.cancel(coeff/((r-1) if j==11 else (r+1))).free_symbols
        pivot[p[j]] = sp.cancel(-row.subs(p[j],0)/coeff)
    return {key:sp.cancel(row.subs(pivot,simultaneous=True)) for key,row in rows.items()},pivot


def evaluate(f,lookup):
    if not f:
        return K.zero
    relevant = {s:value for s,value in lookup.items() if f.has(s)}
    if not relevant:
        return K.from_expr(f)
    total = K.zero
    for powers,coeff in sp.Poly(f,*relevant).terms():
        term = K.from_expr(coeff)
        for value,n in zip(relevant.values(),powers):
            if n:
                term *= value**n
        total += term
    return total


def covered(f):
    """All possible denominator primes are e and r(r^4-1)."""
    d = f.denom
    for factor in (M,R,R-1,R+1,R-J,R+J):
        while True:
            q,rem = d.div(factor.numer)
            if rem:
                break
            d=q
    return d.is_ground


@cache
def parent():
    rows,ph = phase_constraints()
    m,target = sp.linear_eq_to_matrix([rows["zwy"],rows["wyz"]],[a,b])
    d = K.from_expr(m.det())
    assert d and covered(d) and covered(1/d)
    values = {a:K.from_expr((target[0]*m[1,1]-target[1]*m[0,1])/m.det()),
              b:K.from_expr((target[1]*m[0,0]-target[0]*m[1,0])/m.det())}
    linear = evaluate(rows["zxx"].diff(U),values)
    assert linear and covered(linear) and covered(1/linear)
    u = -evaluate(rows["zxx"].subs(U,0),values)/linear
    values[U] = u
    assert all(covered(v) for v in values.values())
    rest = {k:evaluate(v,values) for k,v in rows.items()}
    assert not any(rest[k] for k in rest if k not in ("zxy","zyx"))
    assert rest["zxy"] == -rest["zyx"]
    X = M*(R**2+1)+J*(R**2-1)
    assert not u.numer.rem(X.numer**2)
    curve = rest["zxy"].numer
    for gate in (M,R,R-1,R+1,R-J,R+J,X):
        while True:
            q,rem = curve.div(gate.numer)
            if rem:
                break
            curve = q
    assert (curve.degree(0),curve.degree(1))==(4,3)
    values.update({p[0]:K.zero,p[1]:K.zero,p[2]:-K.one,p[3]:-M,
                   p[4]:K.one,p[5]:J*R**2,p[7]:R,p[9]:K.zero})
    values.update({j:evaluate(v,values) for j,v in ph.items()})
    assert all(covered(v) for v in values.values())
    return values,curve
