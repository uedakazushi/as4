"""Original form-I joint phase graph on the intersecting ordinary Möbius locus."""
import json
from functools import cache, reduce
from math import prod

from flint import fmpq_mpoly, fmpq_mpoly_ctx
import first_I_ex311_ordinary_joint as raw

R=raw.R
x,y,u,A,C,k,psi,c,j,d=R.gens()
Z,O=raw.Z,raw.O
AX=(0,1,4,7)
BASE=(u,u-1,u+1,A,k,k-1,k+1,j,j-1,j+1,d)
PIVOTS=((5,0),(18,4),(0,1),(12,3),(25,5),(13,2),(4,6),(2,9),(1,7),(8,10),(17,8))
GATES=(u,u-1,k,k-1,k+1,k*k+1,d,(k+1)*d-1,(k+1)*d-2,
       u*(k+1)*d-1,u*(k+1)*d-2,(k*k-1)*d-2*k,u*(k*k-1)*d-2*k)
BASE_POINT=(u*u*A+u*A**4+A,u*u*A**3+u+A**3,-u*A-A**4,-u*u*A**4-u*A)
BASE_DEN=u*A*A


def monic(q):
    return q/q.leading_coefficient() if q else q


def trim(q,units):
    return monic(raw.strip([q],units)[0])


def content(qs):
    return reduce(lambda a,b:a.gcd(b),qs,Z)


def parts(q,axes):
    groups={}
    for exp,cf in q.to_dict().items():
        key=tuple(exp[i] for i in axes)
        b=list(exp)
        for i in axes:
            b[i]=0
        groups.setdefault(key,{})[tuple(b)]=cf
    return {m:R.from_dict(dd) for m,dd in groups.items()}


def frac(q,idx,n,den,deg=None):
    if not q:
        return Z
    degree=q.degrees()[idx] if deg is None else deg
    return sum((co*n**e*den**(degree-e) for (e,),co in parts(q,(idx,)).items()),Z)


@cache
def phases():
    r1=raw.incidence((0,u,-1,0),(A,0,C,1),k)
    r2=raw.incidence((0,1,-u,0),(A,0,c,1),j)
    rows={i:raw.strip(row+[O if i==12 else d if i==25 else Z],BASE) for i,row in enumerate(r1+r2)}
    pivots=[]
    for i,col in PIVOTS:
        r=rows.pop(i)
        assert trim(r[col],BASE)==O
        pivots.append((col,r))
        for n,v in rows.items():
            if v[col]:
                rows[n]=raw.strip([r[col]*s-v[col]*t for s,t in zip(v,r)],BASE)
    assert all(not any(r[:11]) for r in rows.values())
    residual={i:trim(r[12]+r[11]*psi,BASE) for i,r in rows.items() if any(r)}
    vals={11:psi}
    den=O
    for col,r in reversed(pivots):
        v=-r[12]*den-sum((r[i]*s for i,s in vals.items()),Z)
        g=v.gcd(r[col])
        b=r[col]/g
        vals={i:s*b for i,s in vals.items()}
        vals[col]=v/g
        den*=b
    assert trim(den,BASE)==O
    g=content([*vals.values(),den])
    return residual,[vals[i]/g for i in range(12)]


@cache
def kernel_line():
    res,theta=phases()
    rows=[]
    for i in (6,10,15,19,23):
        q=res[i];l=[q.derivative(t) for t in AX]+[q.subs({t:0 for t in AX})]
        assert q==sum((f*R.gens()[t] for f,t in zip(l,AX)),l[-1])
        degree=max(f.degrees()[8] for f in l if f)
        l=raw.strip([frac(f,8,1-k,1+k,degree) for f in l],BASE)
        lc=next(f.leading_coefficient() for f in l if f)
        rows.append([f/lc for f in l])
    minor=[(-1)**t*raw.determinant([[rows[i][a] for a in range(4) if a!=t] for i in (0,1,3)]) for t in range(4)]
    g=content(minor)
    assert trim(g,BASE+(k*k+1,))==O
    direction=[f/g for f in minor]
    for r in rows:
        assert not sum((a*b for a,b in zip(r,direction)),Z)
        assert not sum((a*b for a,b in zip(r,BASE_POINT)),r[-1]*BASE_DEN)
    # The last two primitive minors cannot simultaneously vanish on this chart.
    split=[]
    for q in direction[2:]:
        f=raw.strip([q],BASE)[0]
        offset=min(m[2] for m in f.to_dict())
        assert all((m[2]-offset)%2==0 for m in f.to_dict())
        split.append(R.from_dict({(*m[:2],(m[2]-offset)//2,*m[3:]):v for m,v in f.to_dict().items()}))
    g=split[0].resultant(split[1],2)
    gate=(k*k-1)*d-2*k
    assert trim(g,(d,k,k-1,k+1,k*k+1,gate))==O
    assert trim(frac(split[0],9,2*k,k*k-1),(u-1,k,k-1,k+1))==O
    return direction


def shifted(q,degree=None,baseline=False):
    if not q:
        return Z
    co=parts(q,AX)
    deg=max(map(sum,co)) if degree is None else degree
    values=BASE_POINT if baseline else [v+x*z for v,z in zip(BASE_POINT,kernel_line())]
    return sum((cf*BASE_DEN**(deg-sum(m))*prod(v**p for v,p in zip(values,m) if p) for m,cf in co.items()),Z)


def check_baseline():
    _,theta=phases()
    th=[shifted(f,2,True) for f in theta]
    matrix={pair:sum((shifted(q,2,True)*v for q,v in zip(row,th)),Z) for pair,row in zip(raw.TWELVE,raw.original()[1]) if pair[1]<6}
    @cache
    def pf(L):
        if not L:
            return O
        return sum(((-1)**(j+1)*matrix[L[0],L[j]]*pf(L[1:j]+L[j+1:]) for j in range(1,len(L))),Z)
    assert not pf(tuple(range(6)))


def descend(q,phase_weight=1):
    m0=min(m[3] for m in q.to_dict())
    q=q/A**m0
    parity={(m[2]+m[3]//3+m[0]+phase_weight*m[6])%2 for m in q.to_dict()}
    assert len(parity)==1 and all(not m[3]%3 for m in q.to_dict())
    return R.from_dict({(m[0],m[1],(m[2]+m[3]//3+m[0]+phase_weight*m[6])//2,m[3]//3,*m[4:]):v for m,v in q.to_dict().items()})


def restrict(q):
    return descend(trim(shifted(frac(q,8,1-k,1+k)),BASE+(x,k*k+1)))


@cache
def cramer():
    rr=phases()[0]
    rows=[]
    for i in (14,21):
        f=restrict(rr[i])
        row=[f.derivative(0),f.derivative(3),f.subs({0:0,3:0})]
        assert row[0]*x+row[1]*A+row[2]==f
        rows.append(row)
    a,b=rows
    vals=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    g=content(vals)
    structural=(d,u-1,k+1)
    assert trim(g,structural)==O
    v,n,den=(f/g for f in vals)
    assert trim(v,structural)==O
    assert monic(n)==monic(((k+1)*d-1)*((k+1)*d-2)*(u*(k*k-1)*d-2*k)**3)
    assert monic(den)==monic(u*(u*(k+1)*d-1)*(u*(k+1)*d-2)*((k*k-1)*d-2*k)**3)
    return v,n,den


def rows_on_graph():
    _,theta=phases()
    data=json.loads(raw.DATA.with_name('scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    source=data['known_six_quadrics']+[r['quadric'] for r in data['records']]+[data['reflected_quadric']]
    ring=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'))
    nn,gg,den=cramer()
    rows=[]
    for index in (0,1,2,3,4,5,9):
        q=fmpq_mpoly(source[index],ring);deg=q.degrees()[-1]
        raw_q=Z
        for m,cf in q.to_dict().items():
            v,w=(theta[i] for i,p in enumerate(m[:12]) for _ in range(p))
            raw_q+=cf*v*w*x**m[12]*y**m[13]*(u*u+1)**m[14]*u**(deg-m[14])
        v=restrict(trim(raw_q,BASE))
        co=parts(v,(0,3));degree=max(map(sum,co))
        f=trim(sum((cf*nn**e*gg**g*den**(degree-e-g) for (e,g),cf in co.items()),Z),GATES)
        assert f.degrees()[6]<=1
        rows.append([f.derivative(6),f.subs({6:0})])
    return rows
