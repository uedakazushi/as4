"""The last two-sided transverse chart has commuting parents at both markings."""
from functools import reduce

from scalar_quarter_b2s_transverse_centered import D,H,U,V,e,incidence,one,pfaffians,ring,s,six,strip,t,zero


def substitute_u(f,numerator,denominator,degree):
    if not f:
        return zero
    grouped={}
    for m,coefficient in f.to_dict().items():
        grouped.setdefault(m[0],{})[(0,)+m[1:]]=coefficient
    return sum((ring.from_dict(row)*numerator**i*denominator**(degree-i) for i,row in grouped.items()),zero)


def check():
    constraints,_,matrix=incidence()
    points=(U,V,H,D,s,t,e,zero,zero)
    rows={n:f.compose(*points) for n,f in constraints.items()}
    units=(e,t+1)
    assert strip(rows[10],units)==(e+1)*(V+H-D)
    for index in range(4):
        first=(U,V,H,V+H if index<3 else D,s,t,e if index<3 else -one,zero,zero)
        current={n:f.compose(*first) for n,f in rows.items()}
        row=current[19]
        den=row.derivative(0)
        assert strip(den,units)==one
        num=U*den-row
        assert not num.derivative(0)
        solved={}
        for n,f in current.items():
            degree=max(0,f.degrees()[0])
            solved[n]=strip(substitute_u(f,num,den,degree),units)
        if index<3:
            assert solved[12]==(t*e+e+1)*H*(V+H)
            assert solved[18]==(e-1)*H*(V+H)
        else:
            assert solved[13]==(t+2)*(V+H-D)
        second=(U,V,zero if index==0 else (-V if index==1 else H),D,s,
                -2*one if index in (2,3) else t,
                one if index==2 else (-one if index==3 else e),zero,zero)
        original=[[f.compose(*first).compose(*second) for f in line] for line in matrix]
        common_degree=max(max(0,f.degrees()[0]) for line in original for f in line)
        num1,den1=num.compose(*second),den.compose(*second)
        evaluated=[[substitute_u(f,num1,den1,common_degree) for f in line] for line in original]
        common=reduce(lambda f,g:f.gcd(g),(f for line in evaluated for f in line if f))
        assert strip(common,units)==one
        pf=pfaffians([[f/common for f in line] for line in evaluated])
        principal=pf(six)
        if index<3:
            assert not principal
        else:
            assert pf(six+(9,11))==16*principal


if __name__=="__main__":
    check()
    print("PASS both commuting finite transverse B2s parents, all four closed charts force the principal Pfaffian to vanish")
