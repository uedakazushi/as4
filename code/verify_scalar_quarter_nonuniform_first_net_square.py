"""Exclude every square-containing nonuniform flag with first plane net N1."""
import sympy as S

from scalar_quarter_nonuniform_square_flag import (Y,parameter_pfaffians,fixed_pfaffians,
                                                   unit_rank_check)


def projection(h,net):
    a,b,c,d = Y
    return [a**2,a*h[0],a*h[1],*net]


def check():
    a,b,c,d = Y
    net = [b*d,c*d,b*c+d**2]
    t=S.Symbol("t",real=True)
    par=projection((b-d,c-t*d),net)
    unit_rank_check(*parameter_pfaffians(par,t),t)
    fixed=[projection((b,c),net), projection((b-d,c),net)]
    for eta in (0,1):
        fixed.append(projection((b-d,c-d),[b*d,c*d,b*c+d**2+eta*a*d]))
        fixed.append(projection((c-b,d),[b*d,c*d+eta*a*b,b*c+d**2]))
    fixed.append(projection((c,d),[b*d,c*d+a*b,b*c+d**2]))
    for quadrics in fixed:
        unit_rank_check(*fixed_pfaffians(quadrics))
    print("PASS: the first ternary net with a square-containing rank-drop flag is empty")


if __name__=="__main__":
    check()
