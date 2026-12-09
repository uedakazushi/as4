"""Cayley-Hamilton inversion from four reduced powers,not a dense inverse.

Every base operation uses the caller's unchanged degree/bit/product bounds.
The final inverse is accepted only by the full coefficient product identity.
"""


def inverse(E,value):
    B=E.base;q=E.q;weights=[B(4),-q[3],q[3]*q[3]-2*q[2],-q[3]**3+3*q[3]*q[2]-3*q[1]];powers=[E.one];traces=[B(4)];elementary=[B.one]
    for k in range(1,5):
        powers.append(powers[-1]*value);traces.append(sum((a*b for a,b in zip(powers[k].values,weights)),B.zero));elementary.append(sum(((-1)**(i-1)*elementary[k-i]*traces[i]for i in range(1,k+1)),B.zero)/k)
    assert elementary[4];num=E(elementary[3])-E(elementary[2])*value+E(elementary[1])*powers[2]-powers[3];result=E.from_poly([c/elementary[4]for c in num.values]);assert value*result==E.one
    return result,elementary[4]
