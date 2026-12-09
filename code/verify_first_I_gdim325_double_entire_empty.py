"""Final rank-zero obstruction at every doubled first-form mark."""
from functools import reduce

from flint import fmpq_mpoly_ctx

import verify_first_I_gdim323_double_tangent_cube as n


R = fmpq_mpoly_ctx.get(('x','y','c','g'))
x,y,c,g = R.gens()
zero,one = R.constant(0),R.constant(1)
F = 1+x*c+y*c**2+c**3
D = 2*c**3+y*c**2-1


def affine(f):
    row = [zero]*9
    for ex,coef in f.to_dict().items():
        if ex[1]:
            continue
        e = ex[4:12]
        assert sum(e)<=1
        j = e.index(1) if any(e) else 8
        row[j] += coef*c**ex[2]*g**ex[3]*x**ex[12]*y**ex[13]
    return row


def constant(f):
    row = affine(f)
    assert not any(row[:8])
    return row[8]


def prim(row):
    content = reduce(lambda f,b:f.gcd(b),(b for b in row if b),zero)
    if not content:
        return row
    div = one
    for gate in (c,D):
        while not content%gate:
            content /= gate
            div *= gate
    return [b/div/next(f for f in row if f).leading_coefficient() for b in row]


def specialize(row):
    degree = max([0]+[f.degrees()[0] for f in row if f])
    G = -c*(c+y)
    X = -1-y*c**2-c**3
    return prim([sum((q*X**i*y**j*c**(h+degree-i)*G**k
                      for (i,j,h,k),q in f.to_dict().items()),zero) for f in row])


def verify():
    word,pair = n.sources()
    v,m,left,right = n.mark,n.tangent,n.left,n.right
    key = n.unit(9)
    aa,dd = word(v,left),word(v,right)
    u = [s-k for s,k in zip(n.sym(aa),n.alt(aa))]
    w = [s-k for s,k in zip(n.sym(dd),n.alt(dd))]
    table = [[constant(pair(row,n.unit(j))) for j in range(6)] for row in (u,w,key)]
    assert table==[[-c,-1-c*x,x,x,c+y,one],
                   [c*y,-c-y,-one,-one,zero,c],
                   [one/2,(x+c*y)/2,c/2,c/2,-one/2,zero]]
    assert 2*(table[0][0]*(table[1][2]*table[2][5]-table[1][5]*table[2][2])
              -table[0][2]*(table[1][0]*table[2][5]-table[1][5]*table[2][0])
              +table[0][5]*(table[1][0]*table[2][2]-table[1][2]*table[2][0]))==F
    p = (n.gamma,0,0,-1)
    def value(a,b):
        q = word(a,b)
        return constant(pair(key,n.sym(q))),constant(pair(key,n.alt(q)))
    assert value(p,p)==(-F,zero)
    assert value(p,m)==value(m,p)==value(m,m)==(zero,zero)
    assert value(m,left)==(one,one) and value(left,m)==(one,-one)
    t = -c*c-(c*y+x)/2
    assert value(p,left)==(t,-g/2) and value(left,p)==(t,g/2)
    M = [n.gamma*a-b+2*n.gamma*(n.gamma+n.y)*z for a,b,z in zip(u,w,key)]
    for j in range(6):
        z = constant(pair(M,n.unit(j)))
        assert not z%F
    Q = n.quadrics()
    conditions = [pair(M,n.unit(j)) for j in range(12)]+[-2*Q[0]+3*Q[1],-3*Q[3]+2*Q[4]]
    rows = []
    for f in conditions:
        r = affine(f)
        # Free phase coordinates start with w4+y^2*w5-2*y*w8+w11, w5-w6, w8-w9.
        changed = [r[7],-r[2],-r[5],r[0]-r[7],r[1]+r[2]-y*y*r[7],
                   r[3],r[4]+r[5]+2*y*r[7],r[6],r[8]]
        rows.append(specialize(changed))
    leftrows = dict(enumerate(rows))
    for i,j in ((6,1),(8,0),(10,5),(12,2)):
        row = leftrows.pop(i)
        q = row[j]
        assert q and prim([q])[0].is_constant()
        for label,s in leftrows.items():
            if s[j]:
                leftrows[label] = prim([q*a-s[j]*b for a,b in zip(s,row)])
    assert leftrows[13]==[zero]*8+[one]
    print('PASS: all doubled t^2=4 first-form AS fibres are empty, including every squarefree cubic.')


if __name__=='__main__':
    verify()
