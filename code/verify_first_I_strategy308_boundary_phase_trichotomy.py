#!/usr/bin/env python3
"""Three possible boundary phases over the entire nonzero, ordinary D=0 chart."""
import hashlib
import itertools
import json
import resource
import signal
from functools import reduce

from flint import fmpq_mpoly, fmpq_mpoly_ctx
import verify_first_I_gdim306_positive_moving_parent as native

R = fmpq_mpoly_ctx.get(('x','y','u','k','C','p','t','q'))
x,y,u,k,C,p,t,q = R.gens()
units = (u,u-1,u+1,k,k-1,k+1,C)
B = fmpq_mpoly_ctx.get(('s','k','V','T','P'))
s,b,V,T,P = B.gens()
H = (b*b-1)*V+2*b
E = s*(b**5-b**4+2*b**3-3*b+1)*V-2*s*b**5-6*s*b**3-4*s*b+b**4+2*b*b-3
bu = (s,s-1,b,b-1,b+1,V,H,E,T)
zero,one=R.constant(0),R.constant(1)
nz,no=native.ZERO,native.ONE
raw_units=(native.u,native.u-1,native.u+1,native.A,native.A-1,native.A+1,native.C)
qpath=native.ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'


def strip(f,gates):
    if not f:
        return f
    for h in gates:
        while not f%h:
            f=f/h
    return f/f.leading_coefficient()


def lift(f):
    return f.compose(x,y,u,k,C)


def phases():
    m,br=native.incidence(native.kernel(),native.frame(),(no,nz,native.C,nz),native.A,(2,3))
    rows=dict(enumerate([z+[nz] for z in m]+[br+[-no]]))
    history=[]
    for i,j in ((12,3),(0,0),(6,6),(3,2),(11,9),(2,8),(1,7),(8,11),(5,4)):
        row=rows.pop(i)
        assert strip(row[j],raw_units)==no
        history.append((j,row))
        for h,old in rows.items():
            if old[j]:
                a=[v*row[j]-w*old[j] for v,w in zip(old,row)]
                g=reduce(lambda f,v:f.gcd(v),a,nz)
                if g:
                    # A nonunit content may occur on row 4. Keep it.
                    d=g/strip(g,raw_units)
                    a=[v/d for v in a]
                rows[h]=a
    assert not any(any(row) for row in rows.values())
    v=[zero]*12
    v[1],v[5],v[10]=p,t,q
    den=one
    for j,row in reversed(history):
        n=-lift(row[-1])*den-sum((lift(g)*a for g,a in zip(row,v)),zero)
        d=lift(row[j])
        g=n.gcd(d)
        n,d=n/g,d/g
        v=[a*d for a in v]
        den=den*d
        v[j]=n
    assert strip(den,units)==one
    return v,den


def original_q():
    v,den=phases()
    assert hashlib.sha256(qpath.read_bytes()).hexdigest()=='5f49b4214c114ee0818528d42414e42b91f886318cc34151ea223ce5c424f55b'
    src=json.loads(qpath.read_text())
    texts=src['known_six_quadrics']+[l['quadric'] for l in src['records']]+[src['reflected_quadric']]
    ring=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    result={}
    for i in (1,2,3,4,5,6,8,9,10,11,13,14,15):
        f=fmpq_mpoly(texts[i-1],ring)
        max_t=f.degrees()[-1]
        target=zero
        for m,cc in f.to_dict().items():
            j,h=[j for j,e in enumerate(m[:12]) for _ in range(e)]
            a,b,d=m[12:]
            target+=cc*v[j]*v[h]*x**a*y**b*(1+u*u)**d*u**(max_t-d)
        result[i]=strip(target,units)
    return result


def det(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum(((-1)**i*f*det([r[:i]+r[i+1:] for r in rows[1:]]) for i,f in enumerate(rows[0])),zero)


def group(f,axes):
    terms={}
    for m,c in f.to_dict().items():
        key=tuple(m[i] for i in axes)
        ee=list(m)
        for i in axes:
            ee[i]=0
        terms.setdefault(key,{})[tuple(ee)]=c
    return {key:f.context().from_dict(data) for key,data in terms.items()}


def cramer(Q):
    rows=[]
    for j in (1,2,11):
        items=group(Q[j],(0,1,5))
        assert set(items)=={(1,0,0),(0,1,0),(0,0,1),(0,0,0)}
        rows.append([items[a] for a in ((1,0,0),(0,1,0),(0,0,1),(0,0,0))])
    cof=[(-1)**j*det([r[:j]+r[j+1:] for r in rows]) for j in range(4)]
    common=reduce(lambda a,b:a.gcd(b),cof)
    assert strip(common,units)==one
    cof=[d/common for d in cof]
    vnum=u+2*(u*u-1)*t
    nominal=(vnum,(k*k-1)*vnum+2*u*k,
             u*u*(k**5-k**4+2*k**3-3*k+1)*vnum+u*(-2*u*u*k**5-6*u*u*k**3-4*u*u*k+k**4+2*k*k-3))
    nominal=tuple(strip(f,units) for f in nominal)
    preunits=units+nominal
    assert strip(cof[-1],preunits)==one
    # Every one of the three displayed factors occurs once, up to original units.
    assert strip(cof[-1],units)==strip(reduce(lambda a,b:a*b,nominal),units)
    images=[]
    for f in cof[:3]:
        g=f.gcd(cof[3])
        images.append((f/g,cof[3]/g))
    def substitute(poly):
        terms=group(poly,(0,1,5))
        nums={}
        dens={}
        common=one
        for m in terms:
            n,d=one,one
            for (a,z),e in zip(images,m):
                n,d=n*a**e,d*z**e
            nums[m],dens[m]=n,d
            common=common*(d/common.gcd(d))
        return strip(sum((f*nums[m]*(common/dens[m]) for m,f in terms.items()),zero),preunits)
    return {i:substitute(f) for i,f in Q.items() if i not in (1,2,11)}


def descent(f):
    d=f.degrees()[6]
    parities={(m[2]+m[6]+m[7])%2 for m in f.monoms()}
    assert len(parities)==1
    parity=parities.pop()
    sums={}
    for m,a in f.to_dict().items():
        xx,yy,ud,kd,cd,pd,td,qd=m
        assert xx==yy==pd==0 and cd%3==0
        ee=((ud+td+qd-parity)//2,kd,0,cd//3,qd)
        dic=sums.setdefault(td,{})
        dic[ee]=dic.get(ee,0)+a
    v=sum((B.from_dict(dic)*(V-1)**h*(2*(s-1))**(d-h) for h,dic in sums.items()),B.constant(0))
    return strip(v,bu)


def small_rows():
    rows={i:descent(f) for i,f in cramer(original_q()).items()}
    forms=[]
    for i in (4,5,6,8,13,14,15):
        a,c=rows[3],rows[i]
        assert a.degrees()[4]==c.degrees()[4]==1
        g=strip(a*c.derivative(4)-c*a.derivative(4),bu)
        assert g.degrees()[3:]==(1,0)
        forms.append(g)
    forms+= [rows[9],rows[10]]
    return forms


def combine(f,g,h):
    a,z=f%h,g%h
    ratio=a.leading_coefficient()/z.leading_coefficient()
    assert a==ratio*z
    return strip(f-ratio*g,bu)


def projection(f,idx,n,d):
    comp=group(f,(idx,))
    bound=f.degrees()[idx]
    return sum((c*n**h*d**(bound-h) for (h,),c in comp.items()),B.constant(0))


def verify():
    forms=small_rows()
    w=combine(forms[4],forms[5],b+1)
    line=combine(forms[0],w,s-1)
    m=(s-1)*(b-1)**2*(b+1)*(b*b+3)/2
    c=(2*s*b**6-4*s*b**5+4*s*b**4-8*s*b**3-2*s*b**2-8*s*b-b**5+b**4-2*b**3+2*b**2+3*b-3)/2
    assert line==m*V+c and c%(b*b+3)==-s*(10*b+6)
    assert (b*b+3).gcd(10*b+6)==1
    # m cannot vanish: all its other factors are structural units.
    planar_units=[b*b+3,T]
    for unit in bu:
        projected=projection(unit,2,-c,m)
        planar_units.extend(f for f,e in projected.factor()[1])
    plane=[strip(projection(f,2,-c,m),planar_units) for f in forms]
    rows=[(f-T*f.derivative(3),f.derivative(3)) for f in plane]
    minors=[]
    for (a,q),(c,d) in itertools.combinations(rows,2):
        f=strip(a*d-c*q,planar_units)
        if f and f not in minors:
            minors.append(f)
    lead=min((f for f in minors if f.degrees()[0]==1),key=len)
    out=reduce(lambda a,b:a.gcd(b),(lead.resultant(f,0) for f in minors))
    assert out/out.leading_coefficient()==b*(b-1)**2*(b*b+3)


if __name__=='__main__':
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    verify()
    print('PASS. On the ordinary first-form D=0 boundary, the marked phase satisfies V*H*E=0.')
