#!/usr/bin/env python3
"""All q=b^2+k a^2 and q=ab divergence-free quadratic derivation orbits."""
import json
from pathlib import Path
import sympy as s
from verify_quadruple211_cy_derivation_orbits import a,b,c,push_derivation


def main():
    k,D1,D2,U,B,V,C,E,F,T=s.symbols('k D1 D2 U B V C E F T')
    y,h=s.symbols('y h');t=s.Symbol('t',nonzero=True);vs=[D1,D2,U,B,V,C,E,F,T]
    H=a*a*(D1*b+D2*c)+a*(U*b*b/2+B*b*c+V*c*c/2)+C*b**3/3+E*b*b*c+F*b*c*c+T*c**3/3
    mons=[a*a*b,a*a*c,a*b*b,a*b*c,a*c*c,b**3,b*b*c,b*c*c,c**3];multipliers=[1,1,2,1,2,3,1,1,3]
    def coefficients(poly):
        pp=s.Poly(s.expand(poly),a,b,c)
        return {v:s.factor(m*pp.coeff_monomial(mon)) for v,m,mon in zip(vs,multipliers,mons)}
    records={};actions={}
    for name in ['square','linear']:
        for eps in ([1,-1] if name=='square' else [1]):
            if name=='square':
                q=b*b+k*a*a;base=s.Matrix([q,-k*a*b,-k*a*c])
                newH=(H.subs({b:eps*b,c:y*a+h*b+t*c},simultaneous=True)+eps*y*(2*k*a*a*b+b**3/3))/(eps*t)
            else:
                q=a*b;base=s.Matrix([q,-b*b/2,0])
                newH=(H.subs(c,y*a+h*b+t*c)+y*a*b*b/2-h*b**3/6)/t
            delta=base+s.Matrix([0,s.diff(H,c),-s.diff(H,b)])
            L=s.Matrix([[eps,h],[0,t]]);w=s.Matrix([0,y]);expected=base+s.Matrix([0,s.diff(newH,c),-s.diff(newH,b)])
            assert (push_derivation(delta,L,w)-expected).applyfunc(s.cancel)==s.zeros(3,1)
            act=coefficients(newH);actions[name,eps]=act;records[name+str(eps)]={str(v):str(e) for v,e in act.items()}
        act=actions[name,1]
        # Nonzero cubic term removes both quadratic-in-c coefficients.
        gauge={h:-F/T,y:-V/(2*T)}
        assert s.cancel(act[F].subs(gauge,simultaneous=True))==0
        assert s.cancel(act[V].subs(gauge,simultaneous=True))==0
        assert s.cancel(act[T]-t*t*T)==0
        # With F=1,T=0, kill E,B; with V=1,T=F=0, kill B,D2.
        gauge={T:0,F:1,t:1,h:-E/2,y:-B/2+V*E/4}
        assert s.cancel(act[E].subs(gauge,simultaneous=True))==0
        assert s.cancel(act[B].subs(gauge,simultaneous=True))==0
        gauge={T:0,F:0,V:1,t:1,h:-B,y:-D2}
        assert s.cancel(act[B].subs(gauge,simultaneous=True))==0
        assert s.cancel(act[D2].subs(gauge,simultaneous=True))==0
        # The degree-one-in-c case is a genuine linear quotient, with no hidden orbit problem.
        M=s.Matrix([[D2,B+2*k],[2*B,2*E],[3*E,1]]) if name=='square' else s.Matrix([[D2,B],[2*B,2*E+1],[3*E-s.Rational(1,2),0]])
        W=s.Matrix([D1,U,C]);newW=s.Matrix([act[v] for v in [D1,U,C]]).subs({T:0,F:0,V:0})
        assert (newW-(W+M*s.Matrix([h,y]))/t).applyfunc(s.cancel)==s.zeros(3,1)
        for v in [D2,B,E]:assert s.cancel(act[v].subs({T:0,F:0,V:0})-v)==0
        minors=[s.factor(M[[i,j],:].det()) for i,j in [(0,1),(0,2),(1,2)]]
        if name=='square':
            assert s.expand(minors[1]-(D2-3*E*(B+2*k)))==0
            assert s.expand(minors[2]-(2*B-6*E*E))==0
            assert all(s.expand(e.subs({B:3*E*E,D2:3*E*(3*E*E+2*k)},simultaneous=True))==0 for e in minors)
            S=s.diag(1,-1,1)
            assert M.subs({D2:-D2,E:-E},simultaneous=True)==S*M*s.diag(-1,1)
        else:
            assert s.factor(minors[2]+(2*E+1)*(3*E-s.Rational(1,2)))==0
            for gauge in [{E:s.Rational(1,6),D2:3*B*B/2},{E:-s.Rational(1,2),B:0}]:
                assert all(s.expand(e.subs(gauge,simultaneous=True))==0 for e in minors)
        records[name+'_linear_matrix']={'matrix':str(M),'minors':list(map(str,minors)),
          'fiber':'{0} disjoint P(k^3 / image M); rank M always 1 or 2'}
    # Full finite residual groups on every positive-c-degree section.
    for name in ['square','linear']:
        choices=[(1,1),(1,-1),(-1,s.I),(-1,-s.I)] if name=='square' else [(1,1),(1,-1)]
        for eps,tt in choices:
            act=actions[name,eps];sub={T:1,F:0,V:0,h:0,y:0,t:tt}
            expected={D1:D1/tt,D2:D2/eps,U:U/(eps*tt),B:B,C:C/tt,E:E/eps}
            assert all(s.cancel(act[v].subs(sub,simultaneous=True)-value)==0 for v,value in expected.items())
        for eps in ([1,-1] if name=='square' else [1]):
            act=actions[name,eps]
            sub={T:0,F:1,E:0,B:0,h:0,y:0,t:1}
            expected={V:V/eps,D1:D1,D2:D2/eps,U:U/eps,C:C}
            assert all(s.cancel(act[v].subs(sub,simultaneous=True)-value)==0 for v,value in expected.items())
            sub={T:0,F:0,V:1,B:0,D2:0,h:0,y:0,t:eps}
            expected={D1:D1/eps,U:U,C:C/eps,E:E/eps}
            assert all(s.cancel(act[v].subs(sub,simultaneous=True)-value)==0 for v,value in expected.items())
    out=Path(__file__).resolve().parents[1]/'certificates/quadruple211_cy_rankone_orbits_certificate.json'
    out.write_text(json.dumps({'status':'PASS','actions':records,
      'scope':'All q=b^2+k a^2 and q=ab orbits and full stabilizers. Only q=k a^2 remains in the Q_0(-1) chart; independent audit pending.'},ensure_ascii=False,indent=2)+'\n')
    print('PASS: all rank-one and linear conic Jordan211 orbits, finite residual groups and projective quotient boundaries')


if __name__=='__main__':main()
