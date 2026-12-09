"""Exact full rank-six positive-positive locus on the B2s difference chart."""
import sympy as sp
from scalar_quarter_two_point_b2s_word_model import quadrics, x, y, z, w
from scalar_quarter_b2s_ex335_positive_words import recognize, matched_words, principal
from scalar_quarter_b2s_ex335_positive_graph import positive_graph, bulk_coordinates, bulk_value, exceptional_value


def check():
    labels=(x*x,x*z,x*w,y*y,y*z,z*w)
    coeff=sp.Matrix([[sp.Poly(f,x,y,z,w).coeff_monomial(k) for k in labels] for f in quadrics('difference')])
    assert coeff.det()==-8
    recognize()
    R,words=matched_words(False)
    h,g,e,x0,y0,i=R.gens()
    P=principal(R,words)
    assert not P%(x0*(g-h-2))

    R,_,P,rows=positive_graph()
    h,b,e,t,y0,i=R.gens()
    d=3*h*h-b
    m=i*i+1
    delta,bnum,dnum,ynum,psi=bulk_coordinates(R)
    q=d*delta-dnum
    assert not rows[0]
    assert rows[1]-rows[2]==(128*(i-1)*d*d*t**4*q)%m
    assert rows[1].derivative(4)==(64*(i+1)*d*t**3*delta)%m
    assert all(not bulk_value(p) for p in rows)
    assert bulk_value(P)==(512*(1+i)*dnum**2*t**4*psi*delta**2)%m
    assert ynum==128*t**4*dnum*psi
    for sign in (-1,1):
        tv=(sign+i)/4
        h0=sign*4*i/3
        q0=q.compose(h,b,e,tv,y0,i)%m
        assert q0.derivative(0).degrees()[:5]==(0,0,0,0,0)
        assert q0.derivative(0) and not q0.compose(h0,b,e,t,y0,i)%m
        first=rows[1].compose(h0,b,e,tv,y0,i)%m
        residual=first/((3*b+4)*(3*b+16)**2)
        assert residual and residual.degrees()[:5]==(0,0,0,0,0)
        assert all(not exceptional_value(row,sign) for row in rows)
        assert exceptional_value(P,sign)==-16*(1+i)*y0
    return True


if __name__=='__main__':
    check()
    print('PASS. Both positive parents have the same simple cubic root. All physical phases recovered, including two exceptional lines.')
