"""Exclude finite nonzero parent coordinates in first form when an ordinary ratio vanishes."""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx

from first_I_direct315_finite_zero_parent import (A, AXES, C, J, O, R, Z, a, c, d,
    determinant, graph, j, k, linear, main_pf, normalize, origin, phase,
    pullback, quadric, strip, substitute, u, univariate_sub, x, y)

CERT = Path(__file__).resolve().parents[1]/'certificates/first_I_direct315_finite_zero_parent.json.gz'
CTX = fmpq_mpoly_ctx.get(('s','h','b','z'))


def sheets():
    theta, eq, units = phase(j,True)
    pars = graph([eq[i] for i in (6,10,13,15)],(0,1,2,3),origin(A),units)
    assert not main_pf(theta,pars,units)

    theta, eq, units = phase(Z,True)
    pars = graph([eq[i] for i in (6,10,15)],(0,1,2),origin(A),units)
    assert normalize(pullback(eq[14],pars),units) == x*x
    assert main_pf(theta,pars,units) == x**3

    theta, eq, units = phase(Z,False)
    opened = units+(d-1,)
    pars = graph([eq[17],eq[19]],(0,1),origin(a),opened)
    E = u*u*d*(A-a)+A*(u*u-1)
    assert normalize(pullback(eq[14],pars),opened)==x*y*E
    assert main_pf(theta,pars,opened)==x*y*y*E
    # If d=1 and d'=1 under J, A=u^2*a. Here a different pivot is a unit.
    special = lambda f:f.compose(x,y,u,u*u*a,C,k,a,c,j,O)
    u0 = (u,u-1,u+1,a)
    rows = [special(eq[15]),special(quadric(theta,10,units))]
    pars = graph(rows,(0,1),[special(v) for v in origin(a)],u0)
    assert normalize(pullback(special(eq[14]),pars),u0) == x*y
    assert main_pf([special(v) for v in theta],pars,u0,special) == x*y*y

    theta, eq, units = phase(j,False)
    q = quadric(theta,10,units)
    row = normalize(substitute(q,J),units)
    pars = graph([eq[6],eq[13],row],(0,1,2),origin(a),units+(j-2,))
    assert not main_pf(theta,pars,units+(j-2,))

    theta, eq, units = phase(2*O,False)
    E = u*u*d*(A-a)+A*(u*u-1)
    pars = graph([eq[i] for i in (6,13,15)],(0,1,2),origin(a),units+(E,))
    assert not main_pf(theta,pars,units+(E,))

    special = lambda f:f.compose(x,y,u,u*u*a,C,k,a,c,j,-O)
    pars = graph([special(eq[6]),special(eq[13])],(0,2),[special(v) for v in origin(a)],u0)
    Pf = main_pf([special(w) for w in theta],pars,u0,special)
    multiple = x*a+y
    assert Pf and not Pf%multiple
    rows = [normalize(pullback(special(eq[i]),pars),u0+(multiple,)) for i in (14,21)]
    lin = [[f.derivative(0),f.derivative(1),f.subs({0:0,1:0})] for f in rows]
    assert all(sum((w*v for w,v in zip(row,(x,y,O))),Z)==f for row,f in zip(lin,rows))
    co = [(-1)**i*determinant([r[:i]+r[i+1:] for r in lin]) for i in range(3)]
    assert normalize(co[-1],u0)==O
    assert not pullback(Pf,[co[0],co[1],Z,Z,co[-1]])


def descend(f):
    """Remove only a common Laurent monomial in the units a,u after changing coordinates."""
    terms = []
    for m,cf in f.to_dict().items():
        X,Y,U,H,cc,K,aa,cc2,J0,dd = m
        assert not (Y or cc or K or cc2 or J0 or dd)
        terms.append((X,U,H,H+aa-X,cf))
    amin = min(q[3] for q in terms)
    assert all((e-amin)%3 == 0 for _,_,_,e,_ in terms)
    terms = [(X,U+(e-amin)//3,H,(e-amin)//3,cf) for X,U,H,e,cf in terms]
    umin = min(q[1] for q in terms)
    assert all((n-umin)%2 == 0 for _,n,_,_,_ in terms)
    return CTX.from_dict({((n-umin)//2,H,e,X):cf for X,n,H,e,cf in terms})


def residual_open():
    theta, eq, units = phase(2*O,False)
    # E=0 and A != u^2*a. Then d+1 = (A-u^2*a)/(u^2*(A-a)) is a unit.
    N, D = -A*(u*u-1),u*u*(A-a)
    opened = units+(d+1,)
    pars = graph([eq[6],eq[13]],(0,1),origin(a),opened)
    def on_E(f):
        return normalize(univariate_sub(f,9,N,D),units)
    assert normalize(on_E(pars[-1]),(u*u*a-A,))==O
    Pf = on_E(main_pf(theta,pars,opened))
    assert Pf and not Pf%x
    new_units = units+(u*u*a-A,x)
    def on_line(f):
        return on_E(normalize(pullback(f,pars),opened))
    line = normalize(on_line(eq[14]),new_units)
    lin_num = -line.subs({1:0})
    lin_den = line.derivative(1)
    assert line==lin_den*y-lin_num and normalize(lin_den,new_units)==O
    def final_poly(f):
        return normalize(univariate_sub(f,1,lin_num,lin_den),new_units)

    raw = [eq[21]]+[quadric(theta,i,opened) for i in range(15) if i != 10]
    assert not final_poly(on_line(quadric(theta,10,opened)))
    polys = [descend(final_poly(on_line(f))) for f in raw]
    s,h,b,z = CTX.gens()
    gates = [s,s-1,h,h-1,h-s,b,z,descend(final_poly(Pf))]
    return polys,gates


def replay(polys,gates):
    compressed = CERT.read_bytes()
    assert hashlib.sha256(compressed).hexdigest()=='5792450d20efa04538b9e6fdb7d09de87fa4d012c32f119bba12a05604fdec14'
    tape = json.loads(gzip.decompress(compressed))
    vals = []
    for op,parents,idx,weights in tape:
        assert all(0<=i<len(vals) for i in parents)
        if op=='input':
            f = polys[idx]
        elif op=='mul':
            f = vals[parents[0]]*CTX.gens()[idx]
        elif op=='div':
            f,remainder = divmod(vals[parents[0]],gates[idx])
            assert not remainder
        else:
            assert op=='lin' and len(weights)==len(parents)
            f = sum((fmpq(w)*vals[i] for i,w in zip(parents,weights)),CTX.constant(0))
        vals.append(f/f.leading_coefficient())
    assert vals[-1]==1 and Counter(r[0] for r in tape)==dict(input=15,div=205,mul=96,lin=161)


def check():
    sheets()
    replay(*residual_open())
    print("PASS first form: all finite parents with Aa nonzero and at least one zero ordinary ratio are excluded")


if __name__=='__main__':
    check()
