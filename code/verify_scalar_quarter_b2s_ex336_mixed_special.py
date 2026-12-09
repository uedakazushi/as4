"""Characteristic-zero closed ratios 0, -1 and -i in all mixed direction charts."""
from itertools import combinations

from sympy import QQ_I,Rational
from sympy.polys.groebnertools import _buchberger
from sympy.polys.rings import ring

from scalar_quarter_b2s_ex336_mixed_rows import (
    B,O,R,X,Y,Z,adapt,e,i,j,mod,parent,pf_function,principal,q,r,setvar,
    substitute,trim,unit,update_inputs,
)
from verify_scalar_quarter_b2s_ex336_mixed_generic import ORIGINAL_PREFIX,ORIGINAL_REST,common_units


def membership(source,target,gates):
    """Reduce a gate multiple of the original Pfaffian against the phase ideal."""
    source=[trim(f,gates) for f in source if f]
    target=trim(target,gates)
    if not target:return
    rows=source+[target]+gates
    indexes=[k for k in range(10) if any(f.degrees()[k]>0 for f in rows)]
    small,*_=ring([R.names()[k] for k in indexes],QQ_I,'grevlex')
    def project(f):
        terms={}
        for m,c in f.to_dict().items():
            exp=tuple(m[k] for k in indexes)
            assert sum(m)==sum(exp)+m[-1] and m[-1]<=1
            value=Rational(str(c))
            coef=QQ_I.dtype(0,value) if m[-1] else QQ_I.dtype(value,0)
            terms[exp]=terms.get(exp,QQ_I.zero)+coef
        return small.from_dict(terms)
    basis=_buchberger([project(f) for f in source],small)
    gate=small.one
    for u in gates:gate*=project(u)
    residual=project(target)
    for _ in range(5):
        residual=residual.rem(basis)
        if not residual:return
        residual*=gate
    assert not residual


def step_special(F,W,value):
    return {k:setvar(v,4,value) for k,v in F.items()},{k:setvar(v,4,value) for k,v in W.items()}


def transverse(value):
    F,original=parent('open')
    W=adapt(original)
    F,original=step_special(F,original,value)
    W={k:setvar(f,4,value) for k,f in W.items()}
    if value==-i:
        assert unit(F['yy']/r,[q,e])
        assert not setvar(principal(original),3,Z)
        return
    gates=[e,q]
    f=F['yy']
    den=f.derivative(1)
    assert unit(den,gates)
    num=-setvar(f,1,Z)
    p=substitute(principal(original),1,num,den)
    assert not setvar(p,3,Z)
    gates.append(r)
    power=max(z.degrees()[1] for z in W.values())
    W=common_units({k:substitute(z,1,num,den,power) for k,z in W.items()},gates)
    src=[substitute(F[k],1,num,den) for k in ('xy','yx')]
    indexes=(
        ('vssttsvt','vssttstv','svsttsvt','svsttstv','uvstvvtt') if value==-O else
        ('uvvssvts','uvvsstvt','uvvssttv','uvsvstvt','uvsvsttv','vssttsvt','vssttstv',
         'uvsttsvt','uvsttstv','vssvstvt','vssvsttv','vssvtsvt','uvvssvtv'))
    pf=pf_function(W)
    for word in indexes:src.append(pf(('us','ut','su','tu')+tuple(word[k:k+2] for k in (0,2,4,6))))
    membership(src,p,gates)


def finite_direction(kind,value):
    F,W=step_special(*parent(kind),value)
    gates=[e]
    if kind=='pole':
        if value==-O:
            assert unit(F['yz'],gates)
            return
        F,W=update_inputs(F,W,'yz',3,gates)
        indices=[143,35]
    elif value==-O:
        assert unit(F['xz']/r,gates)
        F={k:setvar(f,3,Z) for k,f in F.items()}
        W={k:setvar(f,3,Z) for k,f in W.items()}
        indices=[195,159]
    else:
        F,W=update_inputs(F,W,'wy',1,gates)
        indices=[156,195,34,40,90,96,142,198,28,36,84,92,157]
    pf=pf_function(W)
    p=principal(W)
    options=list(combinations(ORIGINAL_REST,4))
    source=[F[k] for k in ('xy','yx')]+[pf(ORIGINAL_PREFIX+options[n]) for n in indices]
    membership(source,p,gates)


if __name__=='__main__':
    for value in (-i,-O,Z):transverse(value)
    for kind in ('intersecting','pole'):
        for value in (-i,-O):finite_direction(kind,value)
    print('PASS. All closed mixed opposite ratios excluded, including one-sided products by reversal.')
