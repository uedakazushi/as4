"""The positive z parent and an arbitrary second ratio on the B2s difference chart."""
from functools import cache
from itertools import combinations,product

import sympy as sp
from flint import fmpq,fmpq_mpoly_ctx

from scalar_quarter_b2s_ex335_positive_words import A,B as source_b,I,h as source_h,phases,marked_rows,word_model

R=fmpq_mpoly_ctx.get(('h','B','q','r','j','e','c','d','X','Y','ii'))
h,B,q,r,j,e,c,d,X,Y,i=R.gens()
Z,O=R.constant(0),R.constant(1)
mod=i*i+1


def conjugate(f):
    return f.compose(h,B,q,r,j,e,c,d,X,Y,-i)


def divide(f,g):
    gc=conjugate(g)
    num,den=f*gc%mod,g*gc%mod
    return None if num%den else num/den


def trim(f,units):
    if not f:return f
    for u in units:
        assert max(u.degrees()[:-1])>0
        while (g:=divide(f,u)) is not None:
            f=g
    return f


def unit(f,gates):
    return bool(f) and max(trim(f,gates).degrees()[:-1])==0


def substitute(f,col,num,den,power=None):
    if not f:return f
    exp=f.degrees()[col] if power is None else power
    result=Z
    for mon,cf in f.to_dict().items():
        m=list(mon);k=m[col];m[col]=0
        result=(result+R.from_dict({tuple(m):cf})*num**k*den**(exp-k))%mod
    return result


def setvar(f,col,value):
    return f.compose(*[value if k==col else v for k,v in enumerate(R.gens())])%mod


def update_inputs(F,W,key,col,gates,linear=False):
    p=F[key]
    a=p.derivative(col)
    assert a and not a.derivative(col) and unit(a,gates)
    b=-setvar(p,col,Z)
    def apply(v,pow):
        return substitute(v,col,b,a,pow)
    if linear:
        assert all(f.degrees()[col]<=1 for f in list(F.values())+list(W.values()))
        F={w:trim(apply(f,1),gates) for w,f in F.items()}
        W={w:apply(f,1) for w,f in W.items()}
    else:
        common=max(f.degrees()[col] for f in W.values())
        F={w:trim(apply(f,None),gates) for w,f in F.items()}
        W={w:apply(f,common) for w,f in W.items()}
    return F,W


@cache
def single_positive():
    v=phases
    p0,q0,r0=sp.symbols('p q r')
    H=source_h;bb=source_b
    fixed={A:bb*H-H**3,v[0]:H+1,v[2]:-1,v[5]:H*(H+1)**2-I*v[4]}
    F={w:sp.expand(f.subs({p0:1,q0:H+1,r0:(bb-H*H)/2}).subs(fixed,simultaneous=True))
       for w,f in marked_rows('z').items()}
    solved=[]
    for word,k in (('wx',4),('wy',7),('xy',10)):
        p=F[word];a=p.coeff(v[k]);assert a and not a.free_symbols
        value=sp.expand(v[k]-p/a)
        solved.append((v[k],value))
        F={w:sp.expand(f.subs(v[k],value)) for w,f in F.items()}
    assert not any(F.values())
    for var,f in reversed(solved):
        fixed[var]=f.subs({k:fixed[k] for k,_ in solved if k in fixed},simultaneous=True).expand()
    fixed[v[5]]=sp.expand(fixed[v[5]].subs(v[4],fixed[v[4]]))
    variables=[H,bb,v[1],v[3],v[6],v[8],v[9],v[11]]
    S=fmpq_mpoly_ctx.get(tuple(map(str,variables))+('ii',))
    def encode(f):
        terms={}
        for m,cf in sp.Poly(f,*variables,extension=I).terms():
            re,im=cf.as_real_imag()
            if re:terms[m+(0,)]=fmpq(str(re))
            if im:terms[m+(1,)]=fmpq(str(im))
        return S.from_dict(terms)
    return {w:encode(f.subs(fixed,simultaneous=True).expand()) for w,f in word_model('difference').items()}


@cache
def parent(kind):
    p0,q0={'open':(O,q),'intersecting':(O,h+1),'pole':(Z,O)}[kind]
    W={w:f.compose(h,B,e*q0,-e*p0,c,d,X,Y,i)%mod for w,f in single_positive().items()}
    F={a+b:sum((co*(W['w'+k+a+b]-i*j*W[k+'w'+a+b])
                for k,co in zip('xyz',(p0,q0,r))),Z)%mod for a,b in product('xyzw',repeat=2)}
    gates=[e,j-i,j-1]
    pivots=(('xz',6),('zy',8),('wx',7)) if kind=='pole' else (('zy',7),('yz',6),('xx',9))
    for key,col in pivots:F,W=update_inputs(F,W,key,col,gates,True)
    if kind=='open':
        gates=gates+[h-q+1]
        F,W=update_inputs(F,W,'wy',8,gates,True)
    if kind=='pole':return F,W
    if kind=='open':
        def change(f):return f.compose(h,B,h+1-q,(r-h*(2*h+2-q))/2,j,e,c,d,X,Y,i)%mod
    else:
        def change(f):return f.compose(h,B,q,(r-2*h*h-2*h)/2,j,e,c,d,X,Y,i)%mod
    return {k:change(f) for k,f in F.items()},{k:change(f) for k,f in W.items()}


def adapt(W):
    trans={'u':{'z':O},'v':{'x':O,'y':h+1,'w':(B-h*h)/2},'s':{'w':O},
           't':{'x':O,'y':h+1-q,'z':(r-h*(2*h+2-q))/2}}
    out={}
    for letters in product('uvst',repeat=4):
        f=Z
        for terms in product(*(trans[a].items() for a in letters)):
            co=O
            for _,v in terms:co*=v
            f+=co*W[''.join(a for a,_ in terms)]
        out[''.join(letters)]=f%mod
    return out


def pf_function(W,symmetric=False):
    @cache
    def pf(ix):
        if not ix:return O
        total=Z
        for k,b in enumerate(ix[1:],1):
            a=ix[0]
            coef=sum(W[c+d] for c in (a,a[::-1]) for d in (b,b[::-1])) if symmetric else W[a+b]
            total+=(-1)**(k+1)*coef*pf(ix[1:k]+ix[k+1:])
        return total%mod
    return pf


def principal(W):
    return pf_function(W,True)(('xx','xz','xw','yy','yz','zw'))


def scalar_multiple(f,g,gates):
    return bool(g) and (u:=divide(f,g)) is not None and unit(u,gates)
