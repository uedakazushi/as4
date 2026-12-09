#!/usr/bin/env python3
"""Exclude the V=0 boundary at every closed coefficient, including two exceptional fields."""
import itertools
import resource
import signal
from functools import reduce
from flint import fmpq_mpoly_ctx, fmpq_poly
import verify_first_I_strategy308_boundary_phase_trichotomy as src
from verify_first_I_strategy309_boundary_H_empty import cross, substitute

R=fmpq_mpoly_ctx.get(('s','k','T','X','Y','Z','P'))
s,k,T,X,Y,Z,P=R.gens()
B=fmpq_mpoly_ctx.get(('s','k'))
ss,h=B.gens()
zero=R.constant(0)
strip,group=src.strip,src.group
start=[s,s-1,k,k-1,k+1,T]
indexes=(1,2,3,4,5,6,8,9,10,11)


def gcd(values):
    vals=list(values)
    return reduce(lambda a,b:a.gcd(b),vals)


def plane(f):
    assert all(not any(m[2:]) for m in f.monoms())
    return B.from_dict({m[:2]:v for m,v in f.to_dict().items()})


def descent(f):
    dd=f.to_dict()
    cweight=lambda m:m[4]-m[0]+m[1]+m[5]
    least=min(map(cweight,dd))
    ur={(m[2]+m[7])%2 for m in dd}
    assert len(ur)==1 and all((cweight(m)-least)%3==0 for m in dd)
    sign=ur.pop()
    return R.from_dict({((m[2]+m[7]-sign)//2,m[3],(cweight(m)-least)//3,m[0],m[1],m[5],m[7]):v for m,v in dd.items()})


def arrays(forms):
    out=[]
    for i in (1,2,11):
        f=forms[i]
        a,b,c=(f.derivative(j) for j in (3,4,5))
        row=(a,b,c,f-a*X-b*Y-c*Z)
        assert all(all(g.degrees()[j]<=0 for j in (3,4,5,6)) for g in row)
        out.append(row)
    return out


def source():
    raw=src.original_q()
    q={i:descent(strip(substitute(raw[i],6,-src.u,2*(src.u**2-1)),src.units)) for i in indexes}
    mats=arrays(q)
    triple=lambda u,v,w:sum((a*b for a,b in zip(cross(u,v),w)),zero)
    minor=lambda j:triple(*[r[:j]+r[j+1:] for r in mats])
    assert not minor(3)
    f=strip(minor(0),start)
    d=f.derivative(2)
    n=T*d-f
    assert d==s*(k+1)**3*(4*s*k**3+4*s*k-k**5+3*k**4-2*k**3-2*k**2+3*k-1)/4
    assert n==-k*(2*s*k**5+6*s*k**3+4*s*k-k**4-2*k*k+3)
    return q,d,n


def leading(f,d):
    return B.from_dict({(0,b):v for (a,b),v in f.to_dict().items() if a==d})


def aspoly(f):
    return fmpq_poly([f.to_dict().get((0,j),0) for j in range(f.degrees()[1]+1)])


def nf_gcd(seq,F):
    ff=aspoly(F)
    assert len(ff.factor()[1])==1 and ff.factor()[1][0][1]==1
    def monic(q):
        q=q%F
        if q:
            lc=aspoly(leading(q,q.degrees()[0]))
            g,inv,_=lc.xgcd(ff)
            assert g==1
            q=q*B.from_dict({(0,j):b for j,b in enumerate(inv.coeffs())})%F
        return q
    ans=B.constant(0)
    for b in seq:
        a,b=monic(ans),monic(b)
        while b:
            a,b=b,monic(a%b)
        ans=a
    return ans


def no_allowed_roots(g,F,gates):
    q=B.constant(1)
    for a in gates:
        q=(q*(a%F)%g)%F
    # Every relevant root must cancel after at most deg_s(g) copies.
    assert not ((q**max(1,g.degrees()[0])%g)%F)


def regular(q,d,n):
    units=start+[f for t in (d,n) for f,e in t.factor()[1]]
    forms={i:strip(substitute(f,2,n,d),units) for i,f in q.items()}
    mats=arrays(forms)
    pairs=[(b,c,r+a*X) for a,b,c,r in mats]
    vectors=[cross(a,b) for a,b in itertools.combinations(pairs,2)]
    yz=[plane(strip(w[2],units)) for w in vectors]
    possible=gcd(a.resultant(b,0) for a,b in itertools.combinations(yz,2))
    assert strip(possible,(h,h-1,h+1))==(h*h+1)*(h**3-2*h*h+h-4)
    gates=[plane(f) for f in units if f.degrees()[2]<=0]
    for F in (h*h+1,h**3-2*h*h+h-4):
        no_allowed_roots(nf_gcd(yz,F),F,gates)
    nu,nz,den=(f/gcd(vectors[0]) for f in vectors[0])
    for v in vectors:
        assert v[0]*den==v[2]*nu and v[1]*den==v[2]*nz
    assert strip(den,units)==1
    def graph(f):
        bl=group(f,(4,5))
        e=max(a+b for a,b in bl)
        out=sum((g*nu**a*nz**b*den**(e-a-b) for (a,b),g in bl.items()),zero)
        assert out.degrees()[1]<=100
        return strip(out,units)
    remaining={i:graph(forms[i]) for i in (3,4,5,6,8,9,10)}
    rows=[remaining[9],remaining[10]]
    f=remaining[3]
    for i in (6,8,4,5):
        g=remaining[i]
        rows.append(strip(f*g.derivative(6)-g*f.derivative(6),units))
    mats=[(f.derivative(3),f-X*f.derivative(3)) for f in rows]
    minors=[plane(strip(a*d-b*c,units)) for (a,b),(c,d) in itertools.combinations(mats,2)]
    return minors,gates


def eliminate_s(minors,gates):
    rows=[strip(f*ss**j,gates) for f in minors for j in range(9-f.degrees()[0])]
    done=[]
    while rows:
        i=min(range(len(rows)),key=lambda a:(rows[a].degrees()[0],len(rows[a]),rows[a].degrees()[1]))
        r=rows.pop(i)
        d=r.degrees()[0]
        same=[r]+[f for f in rows if f.degrees()[0]==d]
        rows=[f for f in rows if f.degrees()[0]!=d]
        pivot=min(same,key=lambda z:(leading(z,d).degrees()[1],len(z)))
        lc=leading(pivot,d)
        new=[]
        for f in same:
            if f==pivot:
                continue
            t,_=divmod(leading(f,d),lc)
            diff=f-t*pivot
            assert diff.degrees()[1]<=100 and all(max(v.p.bit_length(),v.q.bit_length())<=40000 for v in diff.coeffs())
            if diff:
                v=strip(diff,gates)
                if v not in new:
                    new.append(v)
        rows+=new
        if any(f.degrees()[0]==d for f in new):
            rows.append(pivot)
        else:
            done.append(pivot)
    univar=gcd(f for f in done if f.degrees()[0]==0)
    assert univar==(h*h-2*h-1)*(h*h+3)**2*(h*h-h+2)**3
    for F in (h*h-2*h-1,h*h+3,h*h-h+2):
        no_allowed_roots(nf_gcd(minors,F),F,gates)


def exceptional(q,d,n):
    dp,np=plane(d),plane(n)
    p=strip(dp.resultant(np,0),(h,h-1,h+1))
    assert p==(h*h+1)*(h*h+3)*(h*h-h+2)*(h**3-2*h*h+h-4)
    for F in (h*h+1,h*h+3):
        no_allowed_roots(nf_gcd((dp,np),F),F,[ss,ss-1])
    for F,S in ((k*k-k+2,(7-5*k)/8),(k**3-2*k*k+k-4,(13*k*k-38*k+21)/16)):
        assert nf_gcd((dp,np),plane(F))==ss-plane(S)
        def red(f):
            return f.compose(S,k,T,X,Y,Z,P)%F
        eq={i:red(f) for i,f in q.items()}
        mats=arrays(eq)
        if F.degrees()[1]==3:
            for a,b in itertools.combinations(mats,2):
                assert all(not red(a[i]*b[j]-a[j]*b[i]) for i,j in itertools.combinations(range(3),2))
            minors=[red(a[0]*b[3]-a[3]*b[0]) for a,b in itertools.combinations(mats,2)]
            assert minors[0].resultant(minors[1],2)%F
            continue
        v,w=mats[:2]
        ny,nz,den=(red(h) for h in cross((v[1],v[2],v[3]+v[0]*X),(w[1],w[2],w[3]+w[0]*X)))
        assert len({m[2] for m in den.monoms()})==1 and den
        eq2={}
        for j in (3,6,9,10):
            bl=group(eq[j],(4,5))
            e=max(a+b for a,b in bl)
            f=sum((h*ny**a*nz**b*den**(e-a-b) for (a,b),h in bl.items()),zero)%F
            while f and not f%T:
                f=f/T
            eq2[j]=f
        f,g=eq2[9],eq2[10]
        r=(f.derivative(3)*g-g.derivative(3)*f)%F
        v,w=eq2[3],eq2[6]
        elimination=(v*w.derivative(6)-w*v.derivative(6))%F
        a=elimination.resultant(f,3)%F
        assert r.degrees()[3]<=0 and r.resultant(a,2)%F


def verify():
    q,d,n=source()
    minors,gates=regular(q,d,n)
    eliminate_s(minors,gates)
    exceptional(q,d,n)


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. The V=0 ordinary boundary is empty at every closed first-form coefficient.')
