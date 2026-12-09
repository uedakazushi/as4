#!/usr/bin/env python3
"""Full exclusion of s=-r on the actual diagonal generic q+."""
import gzip
import hashlib
import json
import resource
import signal

from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx
from verify_first_I_strategy273_ntrace_source import ROOT, SOURCE, SHA, control, exact, fraction, primitive, strip


R = fmpq_mpoly_ctx.get(('c', 'z', 'l', 'v', 'k', 'Y'))
c, z, l, v, k, Y = R.gens()
zero, one = R.constant(0), R.constant(1)
F = k*k + 2*k - 1
N = 3 + c*c - 4*l
L = 4*l*(1-2*z)
S, Sd = -2*c, 1-c
Xd = 2*(1-c)**2*z*v
Xn = c*(-4*(1+c)*z*v + 2*(1+v)*(1-c)*z*v + c*(v-1))
RAW = [c, 1+c, 1-c, z, 2*z-1, l, l-1, v, v-1, v+1]
EVEN = [c, 1-c, z, 2*z-1, l, l-1, v, v-1, v+1]
P = fmpq_mpoly_ctx.get(('u', 'v', 'k'))
u, w, h = P.gens()
O, I = P.constant(0), P.constant(1)
F2 = h*h + 2*h - 1
COORDS = [(0,1),(0,2),(0,3),(1,0),(1,1),(1,2),(1,3),(2,0),(2,1),(2,2)]
D = u*u*w*w*(u-1)*(u-2)
FACTORS = [u*w,I,I,D,u*w,I,I,D,u*w,I]
CERT = 'first_I_strategy277_antidiagonal_weights.json.gz'


def norm(q, factors):
    return primitive(strip(q % F, factors)) if q else q


def parent(entries):
    if not entries:
        return zero, one
    a = max(i+j+b+e for (i,j,b,e,_),_ in entries)
    d = max(m[0] for m,_ in entries)
    num = sum((fmpq(t)*N**i*(-1)**j*(1+c)**(j+b+d-i)*L**e
               *(1-c)**(a-i-j-b-e)*k**f for (i,j,b,e,f),t in entries),zero)
    return fraction(control(num, (1,4,3,2,0,0)), (1-c)**a*(1+c)**d)


def ycoef(p,j):
    return R.from_dict({m[:5]+(0,):q for m,q in p.to_dict().items() if m[5]==j})


def source():
    payload=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(payload).hexdigest()==SHA
    src=json.loads(gzip.decompress(payload))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    fs=[]
    for row in src['actual_h_one_all15_original_quadratics']:
        num, den = zero, one
        for (xx,yy,bb),field in row:
            assert yy<=1 and not field['imag']
            pn,pd=parent(field['real'])
            qn,qd=parent(field['den'])
            a,b=fraction(pn*qd*Xn**xx*(S*(1+v))**bb*Y**yy, pd*qn*Xd**xx*Sd**bb)
            g=den.gcd(b)
            num=control(num*exact(b,g)+a*exact(den,g), (1,4,3,2,0,0))
            den*=exact(b,g)
        assert den and strip(den,RAW).is_constant()
        fs.append(norm(num,RAW))
    free,lead=ycoef(fs[0],0),ycoef(fs[0],1)
    assert lead==8*(c-1)**2*(c+1)*z*z*v*v
    eq=[]
    for r in fs[1:]:
        raw=control(ycoef(r,0)*lead-ycoef(r,1)*free, (1,4,3,2,0,0))
        q=norm(raw,RAW)
        for bit in (0,1):
            g=R.from_dict({((i-bit)//2,j,b,d,e,0):t for (i,j,b,d,e,_),t in q.to_dict().items() if i%2==bit})
            g=norm(control(g,(2,4,3,2,0,0)),EVEN)
            if g and g not in eq and -g not in eq:
                eq.append(g)
    assert len(eq)==20
    return eq


def matrix():
    rows=[]
    for f in source():
        dz=int(f.degrees()[1])
        # z now denotes u. The former z equals (v-1)/(4uv).
        raw=sum((t*c**i*(v-1)**j*(4*z*v)**(dz-j)*l**a*v**b*k**e
                 for (i,j,a,b,e,_),t in f.to_dict().items()),zero)
        q=primitive(strip(control(raw,(2,6,3,2,0,0)), [z,v,v+1,v-1]))
        blocks={}
        for (i,j,a,b,e,_),t in q.to_dict().items():
            blocks.setdefault((i,a),{})[j,b,e]=t
        assert set(blocks)<=set(COORDS)
        rows.append([exact(P.from_dict(blocks.get(m,{})),d) for m,d in zip(COORDS,FACTORS)])
    return rows


def main():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3,2*1024**3))
    buf=(ROOT/'certificates'/CERT).read_bytes()
    assert hashlib.sha256(buf).hexdigest()=='d55278726f7b6b503e8e5bc96d04dbe801de18b40ff308afd406efc200c51209'
    matrices=matrix()
    weights=json.loads(gzip.decompress(buf))
    assert len(weights)==3
    for j,wire in enumerate(weights):
        ws=[fmpq_mpoly(x,P) for x in wire]
        assert len(ws)==20
        ind,target = [(3,u*w*(w+1)**2),(0,(w+1)**2),(0,(w+1)**3)][j]
        for t,factor in enumerate(FACTORS):
            if j and not factor.compose(j*I,w,h):
                continue
            rhs=target if t==ind else O
            out=O
            for b,row in zip(ws,matrices):
                val=row[t].compose(j*I,w,h) if j else row[t]
                out+=control(b*val,(6,2,0))
            delta=control(out-rhs,(6,2,0))
            quotient,rem=divmod(delta,F2)
            assert not rem and quotient*F2==delta
    print('PASS full generic q+ s=-r actual-AS empty: twenty original trace equations and three exact QQ(k) row identities.')


if __name__=='__main__':
    main()
