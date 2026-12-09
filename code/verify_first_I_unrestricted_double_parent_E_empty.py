"""Exclude simultaneous vanishing of the two intrinsic parent polynomials e and e*."""
import gzip
import hashlib
import json
from collections import Counter
from math import gcd, lcm, prod
from pathlib import Path
import resource
import signal

import sympy as sy
from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx
import verify_first_I_unrestricted_final_phase_rank as source

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT/'certificates/first_I_unrestricted_double_parent_E_empty.json.gz'
PIN = 'e10c1447a9fbb35e41fa27e32d343fcd0ea297e810bd39d3a988cd31e7907724'
R = fmpq_mpoly_ctx.get(('s','p','k','d'))
s,p,k,d = R.gens()
zero = R.constant(0)
one = R.constant(1)
qplus = k*k+2*k-1
norm_n = (p*p+p+1)*(s*s-s+1)
gates = (s,p,s-1,s+1,p-1,p+1,s*p-1,s-p,p*p+p+1,s*s-s+1,k-1,k+1,
         qplus,d,2*s+qplus*d,norm_n-s*p,norm_n+s*p,norm_n-3*s*p)
coords = (s*(1+p)*(d+s),(1-s*s)*(p*d-s),2*s*(1-s*s))


def parent_identities():
    n,u,A,C,a,c = sy.symbols('n u A C a c')
    E = n*A*(u-A)+(u*u-1)*A*C+u*A**3-1
    B = n*u*u*A*a-n*u*A-u*u*A*C+(u*u-1)*A*c+u*u*C*a+u*u-u*A*A*a
    swap = {u:1/u,A:a,a:A,C:c,c:C}
    def solve_linear(f,x):
        slope = sy.diff(f,x)
        assert x not in slope.free_symbols and slope != 0
        return -f.subs(x,0)/slope
    primary = solve_linear(E,C)
    secondary = solve_linear(B.subs(C,primary),c)
    data = {C:primary,c:secondary}
    reduced_B = sy.factor(B.xreplace(swap).subs(data,simultaneous=True))
    M = n*u*A-u*u*A*A-u*A-1
    assert sy.cancel(reduced_B-(a-A)*(a*u*u-A)*(A*u-1)*M/(A*A*u*u*(u*u-1)**2)) == 0
    assert sy.cancel(secondary.subs(a,A/u**2)+(A**3+u)/(A*u)) == 0
    reduced_E = sy.factor(E.xreplace(swap).subs(data,simultaneous=True).subs(a,A/u**2))
    target_n = (A*A+A*u+u*u)*(u**4-u*u+1)/(A*u**3)
    assert sy.cancel(reduced_E-(u-A)*A*(n-target_n)/u**4) == 0
    assert sy.cancel(primary.subs(n,target_n)+(A**3+u**5)/(A*u**3)) == 0
    assert sy.cancel(secondary.subs({a:A/u**2,n:target_n},simultaneous=True)+(A**3+u)/(A*u)) == 0


def descend(raw,numerators,u_powers,p_powers,s,p):
    zero = s.context().constant(0)
    rows = [fmpq_mpoly(t,source.RING).to_dict() for t in raw]
    def weight(m,w):
        return sum(x*y for x,y in zip(m,w))
    min_u,min_p = [min(weight(m,w) for row in rows for m in row) for w in (u_powers,p_powers)]
    limit = max(max(m) for row in rows for m in row)
    powers = [[x**j for j in range(limit+1)] for x in numerators]
    result = []
    for row in rows:
        v = zero
        for m,coefficient in row.items():
            u_degree = weight(m,u_powers)-min_u
            assert u_degree%2 == 0
            v += coefficient*prod(t[i] for t,i in zip(powers,m))*s**(u_degree//2)*p**(weight(m,p_powers)-min_p)
        result.append(v)
    return result


def clean(f,units):
    assert f
    for gate in units:
        while not f%gate:
            f //= gate
    return f/f.leading_coefficient()


def original():
    raw = (ROOT/source.CERT).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == source.PIN
    return json.loads(gzip.decompress(raw))


def sources():
    data = original()
    transform = lambda row: descend(row,(norm_n,one,p,-(p**3+s),k),(-2,1,1,-1,0),(-1,0,0,-1,0),s,p)
    field = data['fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units']
    g0,g1,g2,g3 = transform(field['actual_linear_AS_unit_gamma_coefficients_x0_x1_x2_b'])
    assert not g2
    X,Y,b = coords
    factor = (k*k-1)*(p-1)*(p*p+p+1)*(s+1)*p**2*(p+1)**2*(s-p)**2*(s*p-1)**2*(s-1)**5
    assert g0*X+g1*Y+g3*b == factor*(2*s+qplus*d)
    parent_units = (norm_n-s*p,norm_n+s*p,norm_n-3*s*p)
    assert parent_units == gates[-3:]
    return minors(data,transform,coords,gates)


def minors(data,transform,coords,units):
    X,Y,b = coords
    zero = X.context().constant(0)
    rows = []
    original = data['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']['all15_literal_original_Q_in_physical_unit_phase']
    for i,row in enumerate(original):
        assert row['owner'] == i
        mons,polys = zip(*row['actual_x0_x1_x2_b_quadric'])
        L,F = zero,zero
        for (i0,i1,i2,ib),value in zip(mons,transform(polys)):
            value *= X**i0*Y**i1*b**ib
            assert i0+i1+i2+ib == 2
            if i2 == 1:
                L += value
            else:
                assert i2 == 0
                F += value
        factor = L.gcd(F)
        assert clean(factor,units).is_one()
        rows.append((L//factor,F//factor))
    assert len(rows) == 15 and clean(rows[10][0],units).is_one()
    L0,F0 = rows[10]
    return [clean(L0*F-L*F0,units) for i,(L,F) in enumerate(rows) if i != 10]


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    parent_identities()
    equations = sources()
    result = replay(CERT,PIN,equations,gates,{'source':14,'divide':302,'multiply':115,'combine':293},221)
    assert result.is_one()
    print('PASS. The two parent e polynomials cannot vanish together: 724 rational steps from 14 original minors.')


def replay(path,pin,equations,units,counts,max_width):
    ring = equations[0].context()
    zero = ring.constant(0)
    buf = path.read_bytes()
    assert hashlib.sha256(buf).hexdigest() == pin
    steps = json.loads(gzip.decompress(buf))
    assert Counter(z[0] for z in steps) == counts
    values = []
    for op,*args in steps:
        if op == 'source':
            value = equations[args[0]]
        elif op == 'multiply':
            i,j = args
            value = values[i]*ring.gen(j)
        elif op == 'divide':
            i,j = args
            value,rem = divmod(values[i],units[j])
            assert not rem
        else:
            assert op == 'combine' and 1 <= len(args) <= max_width
            value = sum((int(c)*values[i] for i,c in args),zero)
        assert value and len(value) < 100000 and value.total_degree() <= 100
        cs = value.coeffs()
        assert max(c.height_bits() for c in cs) <= 40000
        value *= fmpq(lcm(*(int(c.q) for c in cs)),gcd(*(int(c.p) for c in cs)))
        values.append(value)
    return values[-1]


if __name__ == '__main__':
    verify()
