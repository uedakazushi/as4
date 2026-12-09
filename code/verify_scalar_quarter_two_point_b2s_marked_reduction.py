"""Full marked stabilizer, both extra-quadric quotients, and a uniform phase exclusion."""
from functools import lru_cache
from itertools import combinations

import sympy as sp

from scalar_quarter_two_point_b2s_word_model import A, B, PAIR_WORDS, phases, word_model, x, y, z, w


def projected(q):
    pol = sp.Poly(q,x,y,z,w)
    coeff = pol.coeff_monomial
    return sp.Matrix([coeff(x*y),coeff(x*w)+coeff(y*y)+coeff(y*z),
                      coeff(z*z),coeff(z*w),coeff(w*w)])


def check_marked_action():
    alpha,beta,delta = sp.symbols("alpha beta delta",nonzero=True)
    change = {x:alpha*x,y:beta*x+delta*y,z:2*beta*x+delta*z,
              w:-2*beta**2*x/alpha+2*beta*delta*y/alpha-3*beta*delta*z/alpha+delta**2*w/alpha}
    transform = lambda q: projected(q.subs(change,simultaneous=True).expand())
    zero = sp.zeros(5,1)
    assert all(transform(q)==zero for q in [x*x,x*z,y*y-y*z,y*w,y*z-x*w])
    assert transform(x*y)==sp.Matrix([alpha*delta,0,0,0,0])
    assert transform(x*w)==sp.Matrix([2*beta*delta,delta**2,0,0,0])
    assert transform(z*w).subs(beta,0)==sp.Matrix([0,0,0,delta**3/alpha,0])
    for eps in [-1,1]:
        residual = transform(w*w-z*z+A*x*y+B*x*w).subs({alpha:eps*delta,beta:0})
        assert residual==delta**2*sp.Matrix([eps*A,B,-1,0,1])
    assert (transform(z*w+A*x*y+B*x*w).subs(beta,0)*alpha/delta**3
            -sp.Matrix([A*alpha**2/delta**2,B*alpha/delta,0,1,0])).applyfunc(sp.cancel)==zero


def check_zero_phase():
    Phi = word_model("zw")
    assert [Phi[w] for w in PAIR_WORDS]==list(phases)
    zero = dict.fromkeys(phases[:4],0)
    for xy in ("zw","wz"):
        for a in "xyzw":
            for b in "xyzw":
                if a in "zw" or b in "zw":
                    assert Phi[xy+a+b].subs(zero)==0
        v4,v5,v6 = phases[4:7]
        assert [Phi[xy+a+b].subs(zero) for a in "xy" for b in "xy"]==[
            -v4 if xy=="zw" else -v5,-v6,v6,0]
    zero.update({phases[4]:1,phases[5]:1})
    mixed = ["xz","xw","yz","yw","zx","wx","zy","wy"]
    @lru_cache(None)
    def pf(rows):
        if not rows:
            return 1
        return sp.expand(sum((-1)**(j+1)*Phi[mixed[rows[0]]+mixed[rows[j]]].subs(zero)
                             *pf(rows[1:j]+rows[j+1:]) for j in range(1,len(rows))))
    v6,v8,v9 = phases[6],phases[8],phases[9]
    assert pf((0,1,3,4,5,6))==-sp.I*v6**2-v8**2
    assert pf((0,2,3,4,5,6))==sp.expand((1+sp.I)*(-v6*v8+v9/2))
    assert pf((0,2,3,5,6,7))==-v9**2


if __name__=="__main__":
    check_marked_action()
    check_zero_phase()
    print("PASS both B2s projection quotients and the uniform zw double-zero phase exclusion")
