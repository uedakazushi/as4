"""An arbitrary single positive U111 mark forces the same positive ratio at the other mark."""
from functools import cache

from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_positive_phase_graph import base, primitive


def verify():
    ring = fmpq_mpoly_ctx.get(('a','h','p','q','r','s','t','u'))
    a,h,p,q,r,s,t,u = ring.gens()
    z,o = ring.constant(0),ring.constant(1)
    def lift(f):
        return sum((c*(a*a-h)**i*(1-a*h)**j*a**(2-i-j)
                    for (i,j),c in f.to_dict().items()),z)
    matrix = [[[lift(f) for f in col] for col in row] for row in base.matrix()]
    def marked_word(mark,other):
        return [(-1 if i<6 else 1)*sum((lift(g)*v for g,v in zip(col,(o,a,h))),z)
                for i,col in enumerate(zip(*(base.word(mark,j) for j in (0,1,other))))]
    # Normalize the true nonzero tenth coordinate to a^4.
    scale = a**4
    phase = {j:scale*v for j,v in ((2,p),(6,q),(7,r),(8,s),(9,t),(11,u),(5,-a),(10,o))}
    phase[3] = ((a*a-h)*(phase[5]+phase[8])-(1-a*h)*(phase[10]+phase[11]))/a-2*phase[7]-2*h*scale
    unknown = (1,0,4)
    word = marked_word(2,3)
    rows = {}
    for i,row in enumerate(matrix):
        contraction = [sum((f*v for f,v in zip(col,word)),z) for col in zip(*row)]
        rows[i] = primitive([contraction[j] for j in unknown]+[
            sum((contraction[j]*f for j,f in phase.items()),z)],(a,))
    pivots = []
    for i,j in enumerate((6,8,10)):
        pivot = rows.pop(j)
        assert pivot[i] and primitive([pivot[i]],(a,))[0].is_constant()
        pivots.append(pivot)
        for label,row in rows.items():
            if row[i]:
                rows[label] = primitive([pivot[i]*v-row[i]*f for v,f in zip(row,pivot)],(a,))
    assert not any(any(row) for row in rows.values())
    for i in reversed(range(3)):
        row = pivots[i]
        phase[unknown[i]] = -(row[3]+sum((row[j]*phase[unknown[j]] for j in range(i+1,3)),z))/row[i]
    m = [[sum((phase[j]*f for j,f in enumerate(col)),z) for col in row] for row in matrix]
    @cache
    def pf(ids):
        if not ids:
            return o
        return sum(((-1)**(j+1)*m[ids[0]][k]*pf(ids[1:j]+ids[j+1:])
                    for j,k in enumerate(ids[1:],1)),z)
    P = pf(tuple(range(6)))
    def check(target,labels,coefficients,images=None):
        total = target*P+sum((f*pf(tuple(int(j,16) for j in label))
                              for label,f in zip(labels,coefficients)),z)
        assert not (total if images is None else total.compose(*images))
    L = s+a*u
    check(h*a**6*L,('0123789b','013479ab','02345789','012357ab','024579ab','01245789','0134578b'),
          (2*o,2*a*a,a,-h,2*a*h,-o,h))
    check(a**7*L,('012359ab','0134578b','0125789b','024579ab','013457ab','0245789b'),
          (a*a,a,-2*o,2*a*a,a*a,-2*a),(a,z,p,q,r,s,t,u))
    check(a**6*(r-h*u),('023458ab','012345ab','012348ab'),(2*h,-h/2,-o),(a,h,p,q,r,-a*u,t,u))
    G = a**3*u-a**3-a*a*t+a*h*u-2*a*h+a*q+u-1
    images = (a,h,p,q,h*u,-a*u,t,u)
    check(a**6*G,('0145789b','0123459a','02345789'),(-4*h,a*a,2*a),images)
    other = marked_word(3,2)
    defects = [sum((f*v for f,v in zip(row,other)),z).compose(*images) for row in m]
    assert [(i,v/G) for i,v in enumerate(defects) if v]==[(6,-a**6*(a**3+1)),(7,-a**8),(9,a**7)]
    print('PASS: a single positive U111 intrinsic mark forces its positive mate at every closed coefficient.')


if __name__=='__main__':
    verify()
