#!/usr/bin/env python3
"""One-sided k²=-1: exclude all four special A values on the common-line locus."""
from functools import lru_cache,reduce

from flint import fmpq_mpoly,fmpq_mpoly_ctx

from verify_first_I_ex279_two_nil_incidence import PHYSICAL,archive,phase_columns
from verify_first_I_ex284_one_sided_nil_curves import (
    A as e, I, ONE, UNITS, cf, fraction, graph, i, row_forms, specialize, strip, u, w,
)


def restricted():
    gates = UNITS+[i,e]
    for a in (u,ONE,-ONE):
        r = u*a
        den = (r-1)*w-(u-a)
        # For a=u this is (u²-1)w. For a=±1, B=0 forbids w=a.
        eta = fraction(-(r-1)*u*(1+w**2),den)
        nn,cc = graph(a,eta,fraction(e))
        forms = row_forms(a,nn,cc,gates+[den])
        residue = forms[0].resultant(forms[1],1)%I
        primitive = strip(residue,gates+[den])
        normalize = lambda x: x/x.leading_coefficient()
        if a == u:
            assert normalize(primitive)==u**2*w-u*w**2-2*u+w
            assert normalize(forms[0])==normalize(u*e-w*(u**2-1)**3)
        else:
            assert normalize(primitive)==(w+a)**3
            reduced = strip(specialize(forms[0],2,-a),UNITS)
            assert normalize(reduced)==normalize(u*e+(u-a)**3)
            num,div = nn
            at_w = specialize(num-3*div,2,-a)
            assert not specialize(at_w,1,-(u-a)**3,u)


C = fmpq_mpoly_ctx.get(("j","v","i","y"))
j,v,ii,y = C.gens()
zero,one = C.constant(0),C.constant(1)
s = v**2
curve = j**2-(s+1)*j+2*s
gaussian = ii**2+1


def remainder(poly):
    return poly%curve%gaussian


def component(poly,index,degree):
    return C.from_dict({m[:index]+(0,)+m[index+1:]:q for m,q in poly.to_dict().items() if m[index]==degree})


def norm(poly):
    a,b = component(poly,0,0),component(poly,0,1)
    value = (a**2+(s+1)*a*b+2*s*b**2)%gaussian
    return component(value,2,0)**2+component(value,2,1)**2


def at_a_u():
    n_num = 3*v**4-j**2*(s-1)**2
    c_num = j*(s-1)**2-s*(s+1)
    phases = [-s*(s+1+2*ii*j),(s**2-1)*(s-ii*j),y,2*ii*j*(s**2-1)]

    @lru_cache(None)
    def evaluated(en,eu,ea,ec,ek):
        power = 18+eu+ea-4*en-3*ec
        assert power>=0
        return remainder(n_num**en*c_num**ec*(ii**ek%gaussian)*v**power)

    pulled = []
    for row in phase_columns():
        values = [sum((c*evaluated(*m[:5]) for m,c in poly.to_dict().items()),zero) for poly in row]
        pulled.append(remainder(sum((a*b for a,b in zip(phases,values)),zero)))
    content = reduce(lambda a,b:a.gcd(b),pulled)
    assert content == v**16*(s+1)*(s-1)**2
    pulled = [z//content for z in pulled]
    context = fmpq_mpoly_ctx.get(tuple("v"+str(i) for i in range(12))+("x","y","t"))
    raw = archive(PHYSICAL)["fresh_all15_literal_original_Q_in_physical_beta_unit_phase"]
    three = []
    for row in raw["all15_literal_original_Q_in_physical_unit_phase"][:3]:
        value = zero
        for m,c in fmpq_mpoly(row["actual_literal_original_Q"],context).to_dict().items():
            dn = m[12]+m[13]
            term = c*remainder(n_num**dn)*(s+1)**m[14]*v**(14-4*dn-m[14])
            for idx,power in enumerate(m[:12]):
                if power:
                    term = remainder(term*pulled[idx]**power)
            value += term
        value = strip(remainder(value),[v,v-1,v+1,v**2+1])
        assert value.degrees()[3] <= 1
        three.append(value)
    first = three[0]
    norms = []
    for row in three[1:]:
        minor = remainder(component(first,3,0)*component(row,3,1)-component(first,3,1)*component(row,3,0))
        norms.append(norm(strip(minor,[v,v-1,v+1,v**2+1])))
    assert all(pol.degrees()[1] == 44 for pol in norms)
    assert norms[0].gcd(norms[1]) == v**16


if __name__ == "__main__":
    restricted()
    at_a_u()
    print("PASS. One-sided common-line A=u,1/u,+1,-1 are all AS-empty; the two native degree-44 norms have gcd u^16.")
