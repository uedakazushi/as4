"""Exclude all unrestricted moving projective-boundary parents in characteristic zero."""
import gzip
import json
from pathlib import Path

from flint import fmpz

from first_I_direct290_phase_parity_rows import parity_rows
import verify_first_I_unrestricted_beta_fixed_qminus_empty as quadratic
import verify_first_I_unrestricted_fixed_divisor_empty as fixed

Q = fixed.Q
theta,y,u,v,k = Q.gens()
zero,one = Q.constant(0),Q.constant(1)
a,b = k*k-1,k*k-2*k-1
delta,d = y*y-theta,u*u-theta
s0 = y*y+2*y*u+theta
xn,xd = a-b*v,a*(v-1)
wn,wd = 2*v,u+1
nn = (3*y*y+theta)*d+4*theta*s0
nd = delta*d
raw_units = (theta,theta-1,delta,y-1,d,u+1,s0,y+u,y*u+theta,
             k,k-1,k+1,k*k+2*k-1,v,v-1,xn,(wn-2*wd)**2-theta*wn**2,
             (1-y)*wn-2*wd,(1-theta)*wn-2*(y+1)*wd,nn,nn-nd,nn+nd,nn-3*nd)
cert = Path(__file__).resolve().parents[1]/"certificates/first_I_unrestricted_moving_divisor_empty.json.gz"


def distinct_units(units):
    result = []
    for q in units:
        g = fixed.normalized(q,result)
        assert g
        if not g.is_constant() and g not in result:
            result.append(g)
    return result


def on_divisor(row,units):
    terms = row.to_dict()
    max_l,max_x = row.degrees()[2],row.degrees()[4]
    max_w = max(t[3]+t[5]-t[2] for t in terms)
    groups = {}
    for (i,j,l,p,x,w,e),c in terms.items():
        group = groups.setdefault((l,p+w,x,w),{})
        group[(i,j,0,0,e)] = c
    q = zero
    for (l,p,x,w),coeffs in groups.items():
        q += (Q.from_dict(coeffs)*(-2*theta*s0)**l*nd**(max_l-l)*(u+1)**(max_w+l-p)*
              2**p*xn**x*xd**(max_x-x)*v**w)
    return fixed.normalized(q,units)


def field_rows(rows,units,c0,c1):
    divisor = k*k-c1*k-c0
    result = []
    for row in rows:
        data = (row%divisor).to_dict()
        pair = [Q.from_dict({m[:4]+(0,):v for m,v in data.items() if m[4]==i}) for i in (0,1)]
        assert any(pair)
        for g in units:
            while all(not v%g for v in pair):
                pair = [v//g for v in pair]
        result.append(pair)
    return result


def field_replay(rows,units,c0,c1,tape):
    history = []
    for op,*args in tape:
        if op=="source":
            i, = args
            assert 0<=i<len(rows)
            value = rows[i]
        elif op=="combine":
            value = [zero,zero]
            for i,a,b in args:
                assert 0<=i<len(history)
                real,imag = history[i]
                a,b = fmpz(a),fmpz(b)
                value[0] += a*real+c0*b*imag
                value[1] += b*real+(a+c1*b)*imag
        else:
            i,j = args
            assert 0<=i<len(history)
            if op=="multiply":
                assert 0<=j<4
                value = [h*Q.gens()[j] for h in history[i]]
            else:
                assert op=="divide" and 0<=j<len(units)
                divisions = [divmod(h,units[j]) for h in history[i]]
                assert all(not rem for _,rem in divisions)
                value = [q for q,_ in divisions]
        history.append(quadratic.rational_primitive(value))
    return history[-1]


def main():
    units = distinct_units(raw_units)
    raw,_ = parity_rows()
    rows = []
    for q in raw:
        h = on_divisor(q,units)
        if h and h not in rows:
            rows.append(h)
    assert len(rows)==20
    with gzip.open(cert,"rt") as stream:
        data = json.load(stream)
    assert data["source_sha256"]==fixed.fixed.inf.cubic.DIGEST
    assert [len(data[key]) for key in ("product","y_zero","imaginary","qminus")]==[377,848,759,659]
    assert fixed.replay(rows,Q.gens(),units,data["product"])==-y*y*(k*k+1)*b*b
    closed_units = distinct_units([q.subs({"y":0}) for q in units])
    closed_rows = [fixed.normalized(q.subs({"y":0}),closed_units) for q in rows]
    assert fixed.replay([q for q in closed_rows if q],(theta,u,v,k),closed_units,data["y_zero"])==one
    field_units = [q for q in units if q.degrees()[4]==0]+[y]
    for key,c0,c1 in (("imaginary",-1,0),("qminus",1,2)):
        inputs = field_rows(rows,field_units,c0,c1)
        terminal = field_replay(inputs,field_units,c0,c1,data[key])
        assert all(q.is_constant() for q in terminal) and any(terminal)
    print("PASS the unrestricted moving infinity divisor J=0 is empty at every physical parent.")


if __name__=="__main__":
    main()
