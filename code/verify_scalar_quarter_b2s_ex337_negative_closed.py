"""Negative-negative and the pole, intersecting and commuting negative-mark charts."""
from itertools import combinations

from scalar_quarter_b2s_ex336_mixed_rows import (
    B,O,Z,divide,e,h,i,j,mod,pf_function,principal,q,r,setvar,trim,unit,update_inputs,
)
from scalar_quarter_b2s_ex337_negative_parent import opposite,sheet_gates,shifted
from verify_scalar_quarter_b2s_ex336_mixed_generic import ORIGINAL_PREFIX,ORIGINAL_REST,common_units
from verify_scalar_quarter_b2s_ex336_mixed_special import membership,step_special


def both_negative():
    for kind in ('same','distinct'):
        F,W=opposite(kind)
        src=['xy','xz'] if kind=='same' else ['xx','xy','xz']
        gates=[e] if kind=='same' else [e,h-q-2]
        membership([F[k] for k in src],principal(W),gates)


def pole():
    F,W=opposite('pole')
    gates=[e,j-i,j-1,j+1]
    for key,col in [('yz',3),('yy',1)]:F,W=update_inputs(F,W,key,col,gates)
    assert not setvar(principal(W),4,-i)
    gates=gates+[j+i]
    F,W=update_inputs(F,W,'xy',0,gates)
    W=common_units(W,gates)
    words=list(combinations(ORIGINAL_REST,4))[29]
    f=trim(pf_function(W)(ORIGINAL_PREFIX+words),gates)
    assert f and divide(trim(principal(W),gates),f) is not None


def intersecting():
    F,_=opposite('cross')
    gates=[e,j-i,j+i,j+1,j-1]
    f,g=[shifted(F[k],Z) for k in ('yz','zy')]
    assert f.degrees()[1]<=1 and g.degrees()[1]<=1
    assert f.degrees()[3]<=1 and g.degrees()[3]<=1
    det=(f*g.derivative(3)-g*f.derivative(3))%mod
    assert not setvar(det,1,Z) and unit(divide(det,B),gates)


def commuting():
    for kind in ('trans','cross'):
        F,W=opposite(kind)
        spacing=q if kind=='trans' else Z
        F={k:shifted(f,spacing) for k,f in F.items()}
        W={k:shifted(f,spacing) for k,f in W.items()}
        F,W=step_special(F,W,-i)
        gates=[e,B]+([q] if kind=='trans' else [])
        F,W=update_inputs(F,W,'yz',3,gates)
        if kind=='cross':
            assert unit(F['xz'],gates)
        else:
            assert unit(divide(F['xz'],e-q/4),gates)
            p=setvar(trim(principal(W),gates),5,q/4)
            eq=setvar(F['xx'],5,q/4)
            assert eq and divide(p,eq) is not None


if __name__=='__main__':
    sheet_gates()
    both_negative()
    pole()
    intersecting()
    commuting()
    print('PASS. Negative recognition, both negative ratios, pole, intersecting and commuting strata.')
