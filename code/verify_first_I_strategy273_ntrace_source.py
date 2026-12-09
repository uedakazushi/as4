#!/usr/bin/env python3
"""Actual reflection-invariant coordinates and both closed phase exclusions at n=1+s/r+r/s."""
import gzip,hashlib,json,resource,signal
from pathlib import Path
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from verify_first_I_strategy271_ell_ray_finite import ROOT,SOURCE,SHA,primitive,strip,exact,fraction

R=fmpq_mpoly_ctx.get(('x','r','z','v','k','Y'))
x,r,z,v,k,Y=R.gens()
zero,one=R.constant(0),R.constant(1)
F=k*k+2*k-1
A=x*x+x+1
S=x*r+1
L=(x-1)*((r-1)*(x+1)*z-(x-r))
Xd=2*(x*x-1)*z*v
Xn=S*((2*r-v-1)*(x*x-1)*z*v+(x-r)*(v-1))
RAW_GATES=[x,x-1,x+1,r,z,v,S,x*r-1]
COVER_GATES=[x]
TRACE_GATES=[r,r+1]
CLOSED_GATES=[]
WEIGHTS='first_I_strategy273_ntrace_closed_phases.json.gz'


def control(p,weights):
    if p:
        assert len(p)<=100000 and max(p.degrees())<=100
        assert all(sum(int(e)*w for e,w in zip(m,weights))<=100 for m in p.to_dict())
        assert all(c.height_bits()<=40000 for c in p.coeffs())
    return p


def norm(p,gates):
    return primitive(strip(p%F,gates)) if p else p


def parent(terms):
    if not terms:return zero,one
    d=max(i+l for (i,j,h,l,e),c in terms)
    p=sum((fmpq(c)*A**i*x**(j+d-i-l)*r**(j+h)*L**l*k**e
           for (i,j,h,l,e),c in terms),zero)
    return fraction(p,x**d)


def ycoef(f,degree):
    return R.from_dict({m[:5]+(0,):c for m,c in f.to_dict().items() if m[5]==degree})


def phases():
    # n=A/x, ell=L/x, M=(x-r)(xr-1)/x and s=xr on the actual trace divisor.
    Mnum=(x-r)*(x*r-1)
    delta=(r-1)*(x*x-1)
    t1=L+(x-1)*(x-r)
    t2=L+(x-1)*(x*r-1)
    assert t1==delta*z and t2==delta*(z+1)
    jnum=L**2+(r+1)*(A-3*x)*L+r*A**2-(r*r+4*r+1)*A*x+3*(r*r+r+1)*x**2
    assert jnum==t1*t2
    assert (x*r-r)*Mnum+r*(x*r-1)*L==r*delta*(x*r-1)*z
    assert (x*r-r)*(x*r-r*r)+r*r*L==r*r*t1
    assert 2*Xn+S*(v+1)*Xd==2*r*S*Xd+2*S*(x-r)*(v-1)
    buf=(ROOT/'certificates'/SOURCE).read_bytes()
    assert hashlib.sha256(buf).hexdigest()==SHA
    src=json.loads(gzip.decompress(buf))['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference']
    forms=[]
    for row in src['actual_h_one_all15_original_quadratics']:
        num,den=zero,one
        for (xx,yy,bb),en in row:
            assert yy<=1 and not en['imag']
            p,pd=parent(en['real'])
            q,qd=parent(en['den'])
            a,b=fraction(p*qd*Xn**xx*(S*(1+v))**bb*Y**yy,pd*q*Xd**xx)
            d=den.gcd(b)
            num=control(num*exact(b,d)+a*exact(den,d),(2,1,5,2,0,0))
            den*=exact(b,d)
        assert den and strip(den,RAW_GATES).is_constant()
        forms.append(norm(num,RAW_GATES))
    free,lead=ycoef(forms[0],0),ycoef(forms[0],1)
    assert lead==4*z*r*x*(x-1)*(x+1)*(x*r-1)*v**2
    return [norm(control(ycoef(f,0)*lead-ycoef(f,1)*free,(2,1,5,2,0,0)),RAW_GATES)
            for f in forms[1:]]


def split_traces(g):
    d=g.to_dict()
    dx,dr=map(int,g.degrees()[:2])
    raw=zero
    # x now stands for c and r for tau.  The inverse is ((1+c)/(1-c),(1+tau*c)/(1-tau*c)).
    for (i,j,l,b,e,_),coef in d.items():
        raw+=coef*(1+x)**i*(1-x)**(dx-i)*(1+r*x)**j*(1-r*x)**(dr-j)*z**l*v**b*k**e
    raw=strip(control(raw,(2,3,5,2,0,0)),COVER_GATES)
    out=[]
    for bit in (0,1):
        q=R.from_dict({((i-bit)//2,j,l,b,e,0):c for (i,j,l,b,e,_),c in raw.to_dict().items() if i%2==bit})
        out.append(norm(control(q,(4,3,5,2,0,0)),TRACE_GATES))
    return out


def trace_rows():
    return [p for g in phases() for p in split_traces(g)]


def distinct(rows):
    out=[]
    for g in rows:
        if g and g not in out and -g not in out:out.append(g)
    return out


def closed(rows,index):
    value=(-k,2*k-1)[index]
    return distinct(norm(q.compose(x,r,z,value,k,Y),CLOSED_GATES) for q in rows)


def main():
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    signal.alarm(120)
    rows=trace_rows()
    assert len(rows)==28 and len(distinct(rows))==20
    packed=(ROOT/'certificates'/WEIGHTS).read_bytes()
    assert hashlib.sha256(packed).hexdigest()=='a49a70ab35a0ef9b395e376509cbabeaa802787e3988cd2ba8f6f90392882356'
    cert=gzip.decompress(packed)
    data=json.loads(cert)
    target=(r*(r+1)*z)**3
    for ii,ws in enumerate(data):
        eq=closed(rows,ii)
        w=[fmpq_mpoly(q,R) for q in ws]
        assert len(w)==len(eq)==20
        check=sum((control(a*b,(4,3,5,2,0,0)) for a,b in zip(w,eq)),zero)-target
        correction,rem=divmod(check,F)
        assert not rem and correction*F==check
    print('PASS n=1+s/r+r/s: all 28 true trace equations and exact unit identities for v=-k,2k-1.')


if __name__=='__main__':main()
