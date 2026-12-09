"""Exact original low-tau equations yield a degree<=24 coefficient field.
Independent integer multiplication replay of every NF Euclidean step.
"""
import math
from flint import fmpz_poly,fmpq_poly
from first_I_pencil_boundary_field import Field
from first_I_tau24_small_closed_pencils import trim,divrem


def record(H,R,g):
    assert g.degree()<=24 and max(H.degrees()[1],R.degrees()[1])<=4
    F=Field({'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':[0],'tau_denominator':[1]})
    def poly(P):
        out=[F.zero for b in range(int(P.degrees()[1])+1)]
        for(a,b),c in P.to_dict().items():out[b]=(out[b]+int(c)*F.power(F.k,a))%F.G
        return trim(out)
    a,b=poly(H),poly(R);original=[a,b];steps=[]
    while b:
        q,r=divrem(a,b,F);total=[F.zero]*max(len(a),len(q)+len(b)-1,len(r))
        for i,c in enumerate(q):
            for j,d in enumerate(b):total[i+j]=(total[i+j]+F.mul(c,d))%F.G
        for i,c in enumerate(r):total[i]=(total[i]+c)%F.G
        assert trim(total)==a;steps.append({'quotient':[F.encode(c)for c in q],'remainder':[F.encode(c)for c in r]});a,b=b,r
    assert len(a)==2,'a separate empty or nonlinear tau fiber remains';common=[F.mul(c,F.inv(a[-1]))for c in a];tau=-common[0];D=math.lcm(*(int(c.denominator)for c in tau.coeffs()));A=fmpz_poly([int(c*D)for c in tau.coeffs()]);B=fmpz_poly([D]);assert B.gcd(g).degree()==0
    for P in original:assert not divrem(P,common,F)[1]
    return {'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':[D],'exact_original_tau_gcd':[F.encode(c)for c in common],'exact_original_tau_euclidean_steps':steps}
