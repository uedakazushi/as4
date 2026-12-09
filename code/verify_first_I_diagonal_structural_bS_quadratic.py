#!/usr/bin/env python3
"""A unit leading ideal for X on the entire b=s+1 parent, with ell still free."""
import gzip
import hashlib
import json
from pathlib import Path
import resource
import signal

from flint import fmpq

from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient, primitive
from first_I_diagonal_qplus_general_h_zero_H_unit import general_units
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT/('certificates/first_I_diagonal_qplus_h_one_closed_H_b_equals_s_plus_one_all_AS_'
            'empty_actual_J_original_n_graph_twelve_QQ_unit_global_closed_H_phase_unit.json.gz')
SHA = 'a79332512994b3fe47903ee5e13a3e9c497b99838a6d8db409c3d2c63276de0c'


def rows():
    raw = BASE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SHA
    source = json.loads(gzip.decompress(raw))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    c = Closed()
    a = c.a
    n,s,r,l,k = a.C.gens()
    J = general_units(c)
    ng = a.norm(r*r+r+1,r)
    def specialize(P):
        value = a.Z
        for i in reversed(range(max(0,int(P.degrees()[0]))+1)):
            value = c.add(c.mul(value,ng),a.poly(coefficient(a,P,0,i)))
        return value
    J0 = specialize(J)
    unit = r**3-r*r+r*l-r+1
    assert J0 == a.norm(l*unit,r)
    a.units = [s,s-1,s+1,r,r-1,r+1,r*r+1,r*r+r+1,l,unit]
    mons = [(0,0),(0,1),(1,0),(1,1),(2,0)]
    original = []
    for row in source['actual_h_one_all15_original_quadratics'][:11]:
        entries = {m:a.Z for m in mons}
        for (x,y,b),encoded in row:
            num,den = map(specialize,a.decode(encoded))
            a.unit(den[0])
            a.unit(den[1])
            val = c.mul(num,a.norm(den[1],den[0]))
            entries[x,y] = c.add(entries[x,y],c.mul(val,a.poly((s+1)**b)))
        normalized,_ = c.normalize([entries[m] for m in mons],[a.O])
        original.append(normalized)
    # First row's Y coefficient is a unit. Normalize after subtracting the actual row.
    iv = c.inv(original[0][1])
    pivot = [c.mul(q,iv) for q in original[0]]
    assert not pivot[3][0]
    result = {}
    for i in (1,2,3,4,5,10):
        val = original[i][1]
        back = [c.sub(x,c.mul(val,y)) for x,y in zip(original[i],pivot)]
        row,_ = c.normalize(back,[a.O])
        assert not row[1][0] and all(q[1]==a.o for q in row)
        result[i] = [q[0] for q in row]
    return c,result


def compute():
    c,rows_ = rows()
    a = c.a
    v,s,r,l,k = a.C.gens()  # the old n position is now free for univariate v
    d = (s-r)*(s-r**2)
    xy = a.bound((s-1)*rows_[1][3]-2*rows_[4][3]+2*rows_[10][3])
    assert xy==32*(1-3*k)*(s-1)*s*r*l*r**4*(s**2-1)
    assert c.red(a.pmul(1-3*k,7+3*k)) == -2*a.o
    aa = (-4*k+2)*v*v+2*k*v+25*k-10
    bb = (6*k-3)*v*v+(5*k-3)*v-18*k+7
    cc = (-8*k+4)*v*v+(-12*k+6)*v+11*k-4
    h = 5*k-2
    model = [s*s*aa+s*h,s*s*bb,s*s*cc-h*s**3]
    compact = a.z
    x = v  # unused original n variable serves as x=(X/S-r+1/2)/r
    affine = r*x+r-fmpq(1,2)
    for index,sgn,F,weight in zip((2,3,5),(-1,1,-1),model,(1,2,1)):
        q = [c.red(a.bound(x-sgn*y)) for x,y in zip(rows_[index],rows_[1])]
        assert not q[1] and not q[3]
        lead,rem = divmod(q[4],r*(s-1))
        assert not rem and q[4]==a.pmul(lead,r*(s-1))
        original_lead = lead
        lead = primitive(a,lead)
        scale = lead.leading_coefficient()/original_lead.leading_coefficient()
        for i,j in enumerate((0,2,4)):
            divisor = r*(s-1)*(s+1)**(2-i)
            coeff,rem = divmod(q[j],divisor)
            assert not rem and a.pmul(coeff,divisor)==q[j]
            compact = a.bound(compact+weight*scale*a.pmul(coeff,affine**i))
        true = a.z
        for i in range(3):
            ci = coefficient(a,F,0,i)
            ci,rem = divmod(ci,s**i)
            assert not rem
            true = a.bound(true+a.pmul(a.pmul(ci,d**i),(r*l)**(2-i)))
        assert true==lead
    assert aa+2*bb+cc==a.z
    denominator = r**3*l*(s-1)
    G,rem = divmod(primitive(a,compact),denominator)
    assert not rem and a.pmul(G,denominator)==primitive(a,compact)
    G = primitive(a,G)
    P = (20*k-8)*s*(s+1)*x*x+((6*k-2)*(s*s+1)+(88*k-36)*s)*x+(17*k-7)*(s+1)
    D = 2*k*(r*r+r)+36*k-16
    Dm = (2-6*k)*(r**3+1)+(14-34*k)*(r*r+r)
    Dt = (36*k-16)*r**3+2*k*(r*r+r)
    L1 = s*s*D+s*Dm+Dt
    L0 = s*(-2*k*r**3+(1-k)*(r*r+r)+4*k-2)+(4*k-2)*r**3+(1-k)*(r*r+r)-2*k
    assert G==L1*x+L0-r*l*P and len(G)==44
    assert c.red(a.pmul(h,-12-5*k)) == -a.o
    print('PASS b=S, ell free: unit XY pivot, three true X-quadratics, unit leading ideal, all parent fibres length <=2')


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    compute()
