#!/usr/bin/env python3
"""All-fiber bound and dimension-one theorem on the generic intersecting-parent chart."""
from functools import lru_cache
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx, fmpz_mod_poly_ctx, fq_default_ctx, fq_default_poly_ctx, nmod_poly

from verify_first_I_ex277_other_nil_phase_units import archive
from verify_first_I_ex279_two_nil_incidence import PHYSICAL, phase_columns
from verify_first_I_ex281_common_line_dimension import (
    G, K, U, a, graph, identity, necessary_rows, strip, t,
)

MOD = 65537
T0 = 2*U*K*t-K**2+1
T1 = U*(K**2-1)-2*K*t
BASE = [U,U-1,U+1,U**2+1,K,K-1,K+1,K**2+1]


def primitive_forms(nn,cc,delta):
    gates = BASE+[a,t,a-1,a+1,U-a,U*a-1,delta[0]]
    rows = necessary_rows()
    forms = []
    for j in (1,3):
        row = rows[j]
        nd = max(x.degrees()[0] for x in row)
        cd = max(x.degrees()[3] for x in row)

        @lru_cache(None)
        def term(en,eu,ea,ec,ek):
            return (nn[0]**en*nn[1]**(nd-en)*cc[0]**ec*cc[1]**(cd-ec)*U**eu*a**ea*K**ek)

        image = G.constant(0)
        for i,q in enumerate(row):
            value = sum((v*term(*m[:5]) for m,v in q.to_dict().items()),G.constant(0))
            image += value*t**i*a**(2-i)
        forms.append(strip(image,gates))
    assert [len(f) for f in forms] == [234,442]
    return forms


def specialize(q,index,num,den=identity):
    degree = q.degrees()[index]
    return sum((G.from_dict({m[:index]+(0,)+m[index+1:]:value})*num**m[index]*den**(degree-m[index])
                for m,value in q.to_dict().items()),G.constant(0))


def coefficient(q,index,deg):
    return G.from_dict({m[:index]+(0,)+m[index+1:]:c for m,c in q.to_dict().items() if m[index]==deg})


def monic_polynomial(q):
    return q/q.leading_coefficient()


def all_a_fibers(forms):
    # At either exceptional t value, both A quartics reduce to the same
    # linear pair up to monomials/units. The first is nonzero at every u.
    gates = BASE+[a]
    for value,den in ((K**2-1,2*U*K),(U*(K**2-1),2*K)):
        reduced = [strip(specialize(q,3,value,den),gates) for q in forms]
        assert monic_polynomial(reduced[0]) == U**3-2*U**2*a+2*U-a
        resultant = reduced[0].resultant(reduced[1],1)
        assert monic_polynomial(strip(resultant,BASE)) == U**4+U**2+1
    residual = []
    for degree in (0,4):
        coeffs = [strip(coefficient(q,1,degree),BASE+[t,T0,T1]) for q in forms]
        residual.append(monic_polynomial(strip(coeffs[0].resultant(coeffs[1],3),BASE)))
    assert residual[0]-3*residual[1] == -2*(U**4-1)*(K**2+2*K-1)


def residue_poly(q):
    columns = [[0]*(q.degrees()[3]+1) for _ in range(q.degrees()[1]+1)]
    for (eu,ea,ek,et),c in q.to_dict().items():
        value = int(c.p)*pow(int(c.q),-1,MOD)
        columns[ea][et] = (columns[ea][et]+value*pow(2,eu,MOD)*pow(3,ek,MOD))%MOD
    return [nmod_poly(col,MOD) for col in columns]


def mod_eval(q,values):
    return sum(int(c.p)*pow(int(c.q),-1,MOD)*prod(pow(v,e,MOD) for v,e in zip(values,m))
               for m,c in q.to_dict().items())%MOD


class OriginalTwoRows:
    def __init__(self):
        self.phase = phase_columns()
        ctx = fmpq_mpoly_ctx.get(tuple("v"+str(j) for j in range(12))+("x","y","t"))
        rows = archive(PHYSICAL)["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
        self.quadrics = [fmpq_mpoly(row["actual_literal_original_Q"],ctx)
                         for row in rows["all15_literal_original_Q_in_physical_unit_phase"][:2]]

    def determinant(self,av,tv,nn,cc):
        u,k = 2,3
        args = (u,av,k,tv)
        n,c = [mod_eval(num,args)*pow(mod_eval(den,args),-1,MOD)%MOD for num,den in (nn,cc)]
        r,s = u*av%MOD,u*u
        p = tv*pow(av,-1,MOD)%MOD
        x0 = -(s*(r+1)+r*(r+s)*p)*pow(2*r*(s**2-1),-1,MOD)%MOD
        X = (1-p)*pow(2,-1,MOD)%MOD
        matrix = [[mod_eval(q,(n,u,av,c,k,0)) for q in row] for row in self.phase]

        def at(y):
            original = [sum(z*w for z,w in zip(row,(x0,X,y,p)))%MOD for row in matrix]
            return [mod_eval(q,(*original,n,n,(u+pow(u,-1,MOD))%MOD)) for q in self.quadrics]
        b0,b1,b2 = map(at,(0,1,2))
        assert [(2*x-y)%MOD for x,y in zip(b1,b0)] == b2
        return (b0[0]*b1[1]-b0[1]*b1[0])%MOD


def check_factors(forms,nn,cc):
    eliminant = forms[0].resultant(forms[1],1)
    assert len(eliminant) == 26816 and eliminant.degrees() == (52,0,64,31)
    content,factors = eliminant.factor()
    verified = G.constant(content)
    for f,e in factors:
        verified *= f**e
    assert verified == eliminant
    factor_list = []
    for f,e in factors:
        degree = f.degrees()[3]
        if degree == 0:
            assert strip(f,BASE).is_constant()
        else:
            assert strip(coefficient(f,3,degree),BASE).is_constant()
            if monic_polynomial(f) != t:
                factor_list.append(f)
    assert sum(f.degrees()[3] for f in factor_list) == 20
    assert len(factor_list) == 9
    gates = ((U,identity),(identity,U),(identity,identity),(-identity,identity))
    reductions = [residue_poly(q) for q in forms]
    field = fmpz_mod_poly_ctx(MOD)
    physical = OriginalTwoRows()
    forbidden = 0
    actual = []
    for f in factor_list:
        if monic_polynomial(f) in [monic_polynomial(T0),monic_polynomial(T1)]:
            continue
        sites = [(value,den) for value,den in gates
                 if all(not specialize(q,1,value,den)%f for q in forms)]
        assert len(sites) <= 1
        subfactors = residue_poly(f)[0].factor()[1]
        assert sum(g.degree() for g,e in subfactors if e==1) == f.degrees()[3]
        for g,e in subfactors:
            ext = fq_default_ctx(modulus=field([int(c) for c in g.coeffs()]),var="b")
            ring = fq_default_poly_ctx(ext)
            root = ext.gen()

            def image(columns):
                return ring([sum((ext(int(c))*root**i for i,c in enumerate(column.coeffs())),
                                 ext.zero()) for column in columns])
            left,right = [image(columns) for columns in reductions]
            assert left.degree() == right.degree() == 4
            common = left.gcd(right)
            assert common.degree() == 1
            if sites:
                value,den = sites[0]
                av = mod_eval(value,(2,0,3,0))*pow(mod_eval(den,(2,0,3,0)),-1,MOD)%MOD
                assert common(ext(av)).is_zero()
            else:
                assert g.degree() == 1
                tv = -int(g[0])%MOD
                at = nmod_poly([int(q(tv)) for q in reductions[0]],MOD)
                bt = nmod_poly([int(q(tv)) for q in reductions[1]],MOD)
                point = at.gcd(bt)
                assert point.degree() == 1 and int(point[1]) == 1
                av = -int(point[0])%MOD
                assert av not in (0,1,MOD-1,2,pow(2,-1,MOD))
                assert mod_eval(nn[1],(2,av,3,tv)) and mod_eval(cc[1],(2,av,3,tv))
                det = physical.determinant(av,tv,nn,cc)
                assert det
                actual.append(det)
        forbidden += bool(sites)
    assert forbidden == 4
    assert sorted(actual) == sorted([50574,17840,17941,25666,1464,50938,38533,51292])


if __name__ == "__main__":
    nn,cc,delta = graph()
    forms = primitive_forms(nn,cc,delta)
    all_a_fibers(forms)
    check_factors(forms,nn,cc)
    print("PASS. Every generic-chart (u,k) fiber is finite, and the h=0 image has dimension at most one.")
