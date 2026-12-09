"""Exclude the entire nonzero alternating contraction at a doubled first-form mark."""
from functools import reduce
from math import prod

from flint import fmpq_mpoly_ctx

import verify_first_I_gdim323_double_tangent_cube as native


R = fmpq_mpoly_ctx.get(('x','y','a','c','g','h'))
x,y,a,c,g,h = R.gens()
zero,one = R.constant(0),R.constant(1)
T = fmpq_mpoly_ctx.get(('p','v','X','G'))
p,v,X,G = T.gens()
Z,O = T.constant(0),T.constant(1)
H = p**3*v+p*G-v
UNITS = (p,v,H)
PIVOTS = ((0,0),(1,3),(2,2),(6,5),(8,6),(10,1),(12,7),(15,4))


def affine(q):
    out = [zero]*9
    for ex,coeff in q.to_dict().items():
        states = ex[4:12]
        assert sum(states)<=1
        index = states.index(1) if any(states) else 8
        out[index] += coeff*a**ex[0]*c**ex[2]*g**ex[3]*x**ex[-2]*y**ex[-1]
    return out


def source_rows():
    word,pair = native.sources()
    E = [native.unit(j) for j in range(12)]
    sa = native.sym(word(native.mark,native.left))
    sd = native.sym(word(native.mark,native.right))
    mm = word(native.tangent,native.tangent)
    w = [v0+8*native.gamma*l-8*native.alpha*r for v0,l,r in zip(mm,sa,sd)]
    rows = []
    for ej in E:
        base = affine(pair(w,ej))
        tangent = affine(pair(E[9],ej))
        rows.append([f+h*q for f,q in zip(base,tangent)])
    q = native.quadrics()
    Q = [-2*q[0]+3*q[1],-3*q[3]+2*q[4],
         native.y*q[0]-3*q[2]+3*q[5]-9*q[7]+12*q[8],
         -native.y*q[0]-9*q[2]-3*q[5]-27*q[7]+24*q[9],
         q[10],6*q[3]-4*q[12]+3*q[13]]
    rows += [affine(f) for f in Q]
    first = [u+w for u,w in zip(rows[16],rows[10])]
    second = [u+w/2 for u,w in zip(rows[17],rows[6])]
    assert first[:8]==second[:8]==[zero]*8
    assert 4*first[8]==16*a*a+c*(8*x*a+8*y*c+8*g+h-8)
    assert 8*second[8]==16*c*c+a*(8*x*a+8*y*c-8*g-h-8)
    return rows


def primitive(row):
    content = reduce(lambda q,f:q.gcd(f),(f for f in row if f),Z)
    if not content:
        return row
    div = O
    for gate in UNITS:
        while not content%gate:
            content /= gate
            div *= gate
    scalar = next(f for f in row if f).leading_coefficient()
    return [f/div/scalar for f in row]


def pullback(row):
    u = p*v
    images = ((X,u),(p-p*X-v*(p**3+1),u),(u,O),(v,O),(G,O),(-8*H,p))
    degrees = [max([0]+[f.degrees()[i] for f in row if f]) for i in range(6)]
    result = []
    for f in row:
        terms = (coeff*prod(n**i*d**(deg-i) for (n,d),deg,i in zip(images,degrees,ex))
                 for ex,coeff in f.to_dict().items())
        result.append(sum(terms,Z))
    return primitive(result)


def verify():
    rows = {i:pullback(row) for i,row in enumerate(source_rows())}
    for i,j in PIVOTS:
        row = rows.pop(i)
        pivot = row[j]
        assert pivot and primitive([pivot])[0].is_constant()
        for label,other in rows.items():
            if other[j]:
                rows[label] = primitive([pivot*f-other[j]*b for f,b in zip(other,row)])
    assert rows[13]==[Z]*8+[O]
    print('PASS: every first-form t^2=4 AS fibre has zero alternating contraction at its doubled mark.')


if __name__=='__main__':
    verify()
