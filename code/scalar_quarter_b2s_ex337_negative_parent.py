"""Exact native word source for a negative exceptional parent on the B2s difference net."""
from functools import cache
from itertools import product

import sympy as sp
from flint import fmpq, fmpq_mpoly_ctx

from scalar_quarter_b2s_ex335_positive_words import A,B as original_b,I,phases,word_model
from scalar_quarter_b2s_ex336_mixed_rows import (
    B,O,X,Y,Z,c,d,e,h,i,j,mod,principal,q,r,setvar,update_inputs,
)
from verify_scalar_quarter_b2s_ex336_mixed_generic import common_units

H,Q,T=sp.symbols('h q r')


@cache
def negative_rows(pole):
    v=phases
    p0,q0=(0,1) if pole else (1,Q)
    source=word_model('difference')
    fixed={v[0]:sp.sympify(q0),v[2]:sp.sympify(-p0)}
    rows={a+b:sp.expand(sum(co*(source['z'+u+a+b]+I*source[u+'z'+a+b])
                        for u,co in zip('xyw',(p0,q0,T))).subs(fixed))
          for a,b in product('xyzw',repeat=2)}
    steps=(('wx',6),('wy',1),('xz',4),('xw',5),('xx',10)) if pole else (
           ('wx',4),('yz',5),('wy',7),('yw',6))
    for key,n in steps:
        f=rows[key];coef=f.coeff(v[n])
        assert coef and not coef.free_symbols
        value=sp.expand(v[n]-f/coef)
        rows={k:sp.expand(a.subs(v[n],value)) for k,a in rows.items()}
        fixed={k:sp.expand(a.subs(v[n],value)) for k,a in fixed.items()}
        fixed[v[n]]=value
    if pole:
        assert rows['yy']==-I/2
    else:
        b=original_b;m=sp.Symbol('m')
        a0=(Q+1)*(b-(Q-1)**2)-4*T
        assert sp.expand(rows['xw']-I*(A-a0))==0
        assert sp.expand(rows['xy'].subs(A,a0).subs(T,m+Q*(Q+1))
                         -I*m*(2*m+3*Q*Q+1-b)/2)==0
    return rows,fixed


@cache
def sheet_words(sheet):
    v=phases
    local_y=sp.Symbol('Y');b=original_b
    rows,fixed=negative_rows(False)
    Q0,T0=(H-1,H*(H-1)) if sheet==1 else (H+1,(b-H**2)/2)
    geo={A:b*H-H**3,Q:Q0,T:T0}
    def change(f):
        return sp.expand(f.subs(geo,simultaneous=True).subs(v[11],local_y+v[10]))
    eq=change(rows['xx'])
    assert eq.coeff(v[10])==-2*I
    value=sp.expand(v[10]-eq/(-2*I))
    assert all(not sp.expand(change(f).subs(v[10],value)) for f in rows.values())
    fixed={k:sp.expand(change(f).subs(v[10],value)) for k,f in fixed.items()}
    fixed.update({v[10]:value,v[11]:local_y+value,A:geo[A]})
    inputs=[H,b,v[1],v[3],v[8],v[9],local_y]
    ring=fmpq_mpoly_ctx.get(('h','B','a','b','c','x','y','ii'))
    def encode(f):
        terms={}
        for m,coef in sp.Poly(f,*inputs,extension=I).terms():
            re,im=coef.as_real_imag()
            if re:terms[m+(0,)]=fmpq(str(re))
            if im:terms[m+(1,)]=fmpq(str(im))
        return ring.from_dict(terms)
    return {w:encode(f.subs(fixed,simultaneous=True).expand())
            for w,f in word_model('difference').items()}


def sheet_gates():
    negative_rows(True)
    for chart in (1,2):
        W={w:f.compose(h,B,e,d,c,X,Y,i) for w,f in sheet_words(chart).items()}
        p=principal(W)
        if chart==2:assert not p
        else:assert p and not setvar(p,1,3*h*h-6*h+4)


@cache
def opposite(kind):
    """Recognize wM=ij Mw using its projective direction and independent scale e."""
    p0,q0= (Z,O) if kind=='pole' else (O,q)
    r0,b0=r,B
    both=kind in ('same','distinct')
    if both:
        g=h if kind=='same' else q
        q0,r0=g+1,-g*(g+1)
        if kind=='distinct':b0=h*h+h*q+q*q
    W={w:f.compose(h,b0,e*q0,-e*p0,c,X,Y,i)%mod for w,f in sheet_words(1).items()}
    ratio=-O if both else j
    F={a+b:sum((co*(W['w'+k+a+b]-i*ratio*W[k+'w'+a+b])
                for k,co in zip('xyz',(p0,q0,r0))),Z)%mod for a,b in product('xyzw',repeat=2)}
    gates=[e] if both else [e,j-i,j-1,j+1]
    steps={'same':[('wy',6),('yz',8),('xx',9)],'distinct':[('wy',6),('yz',8)],
           'pole':[('zy',8),('wx',6),('xx',9)],'cross':[('wy',6),('xy',9)],
           'trans':[('wy',6),('xy',9),('zy',8)]}[kind]
    if kind=='distinct':gates=gates+[h-q-2]
    if kind=='trans':gates=gates+[h-q-1]
    for key,col in steps:F,W=update_inputs(F,W,key,col,gates,True)
    if kind in ('trans','cross'):
        spacing=q if kind=='trans' else Z
        def change(p):return setvar(p,2,h-1-spacing)
        F={a:change(v) for a,v in F.items()}
        W={a:change(v) for a,v in W.items()}
    return F,W


def shifted(f,spacing):
    return f.compose(h,B+3*h*h-6*h+4,q,r-h*h+h*(spacing+1),j,e,c,d,X,Y,i)%mod


@cache
def adapted():
    _,W=opposite('trans')
    gen={'u':{'z':O},'v':{'x':O,'y':h-1,'w':h*(h-1)},'s':{'w':O},
         't':{'x':O,'y':h-1-q,'z':r}}
    D={}
    for word in product('uvst',repeat=4):
        value=Z
        for terms in product(*(gen[a].items() for a in word)):
            coef=O
            for _,f in terms:coef*=f
            value+=coef*W[''.join(k for k,_ in terms)]
        D[''.join(word)]=value%mod
    return common_units(D,[e,j-1,j+1,j-i,q])
