"""Cover the remaining transverse opposite ratios by exact Gaussian-rational reductions."""
from functools import cache
from itertools import combinations

from scalar_quarter_b2s_ex336_mixed_rows import (
    B,O,X,Y,Z,c,d,divide,e,h,i,j,mod,pf_function,principal,q,r,setvar,substitute,
    trim,unit,update_inputs,
)
from scalar_quarter_b2s_ex337_negative_parent import adapted,opposite,shifted
from verify_scalar_quarter_b2s_ex336_mixed_generic import ORIGINAL_PREFIX,ORIGINAL_REST,PREFIX,common_units
from verify_scalar_quarter_b2s_ex336_mixed_special import membership

GATES=[q,q-2,j-i,j+i,j+1,j-1,e]


@cache
def minors():
    F,_=opposite('trans')
    rows=[]
    for key in ('yz','zx'):
        f=shifted(F[key],q)
        a,b,c0=(f.derivative(ix) for ix in (1,3,0))
        g=(f-a*B-b*r-c0*h)%mod
        assert all(v.degrees()[ix]<=0 for v in (a,b,c0,g) for ix in (1,3,0))
        rows.append((a,b,c0,g))
    def delta(a,b):
        return (rows[0][a]*rows[1][b]-rows[0][b]*rows[1][a])%mod
    return delta


def common_factors(vals,gates):
    for u in gates:
        while all(divide(f,u) is not None for f in vals):
            vals=[divide(f,u) for f in vals]
    return vals


@cache
def cramer():
    m=minors()
    den,h1,r1=m(1,2),-m(1,0),-m(0,2)
    h0=(q+2)/3;r0=-(q+2)**2/6
    assert not (m(1,3)+den*h0)%mod and not (m(3,2)+den*r0)%mod
    den,h1,r1=common_factors([den,h1,r1],GATES)
    assert unit(den,GATES)
    return den,h1,r1,h0,r0


def graph(f,zero_ratio=False):
    den,h1,r1,h0,r0=cramer()
    ratio=Z if zero_ratio else j
    if zero_ratio:
        den,h1,r1=[setvar(f,4,Z) for f in (den,h1,r1)]
    n=h0+B*h1
    v=r0+B*r1
    return f.compose(n,(B*den+3*n*n-6*n+4)%mod,q,(v-n*n+n*(q+1))%mod,
                     ratio,e,c,d,X,Y,i)%mod


def general():
    gates=GATES+[B,j]
    F,W=opposite('trans')
    def pulled(f):return trim(graph(f),gates)
    p=pulled(principal(W));assert p.degrees()[1]==1
    pf=pf_function(adapted())
    g=pulled(pf(PREFIX+('vs','tu')))
    assert g and g.degrees()[1]==0
    src=[F['xx'],pf(PREFIX+('vs','vv')),pf(PREFIX+('tu','vv'))]
    constants=[g]
    for f in src:
        v=pulled(f)
        assert v.degrees()[1]==1
        assert divide((v*p.derivative(1)-p*v.derivative(1))%mod,g) is not None
        constants.append(setvar(v,1,Z))
    membership(constants,O,GATES+[j])


def spacing_two():
    gates=[e,j-i,j+i,j-1,j+1]
    F,W=opposite('trans')
    m=minors()
    assert all(not setvar(m(a,b),2,2*O) for a,b in ((1,2),(1,3),(2,3)))
    eq=setvar(m(0,3),2,2*O)
    assert eq.degrees()[5]==1
    den,num=common_factors([eq.derivative(5),-setvar(eq,5,Z)],gates)
    assert unit(den,gates)
    assert not substitute(eq,5,num,den)
    def change(f):return setvar(shifted(f,q),2,2*O)
    F={k:trim(substitute(change(f),5,num,den),gates) for k,f in F.items()}
    W={k:change(f) for k,f in W.items()}
    deg=max(f.degrees()[5] for f in W.values())
    W={k:substitute(f,5,num,den,deg) for k,f in W.items()}
    F,W=update_inputs(F,W,'yz',0,gates)
    W=common_units(W,gates)
    borders=list(combinations(ORIGINAL_REST,4))
    pf=pf_function(W)
    rows=[F['xx']]+[pf(ORIGINAL_PREFIX+borders[n]) for n in (34,49,90,105,65,121,156,176)]
    membership(rows,principal(W),[B,j-i,j+i,j-1,j+1])


def zero():
    F,W=opposite('trans')
    gates=[e,q,q-2,B]
    raw=common_units({k:graph(f,True) for k,f in adapted().items()},gates)
    pf=pf_function(raw)
    prefix=('us','ut','su','sv','uv','ts')
    rows=[graph(F['xx'],True),pf(prefix+('vs','tu')),pf(prefix+('tu','vv'))]
    membership(rows,graph(principal(W),True),gates)


if __name__=='__main__':
    spacing_two()
    zero()
    general()
    print('PASS. All remaining transverse negative-marked phases, including spacing 2 and ratio zero.')
