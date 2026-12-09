"""Nonvanishing of the cubic tangent product at every doubled first-form mark."""
from itertools import combinations
import json

from flint import fmpq_mpoly, fmpq_mpoly_ctx

import verify_first_I_gdim306_positive_moving_parent as native


R = fmpq_mpoly_ctx.get(('a','b','c','g','w4','w5','w6','w7','w8','w9','w10','w11','x','y'))
alpha,beta,gamma,g,*tail = R.gens()
*phase,x,y = tail
w4,w5,w6,w7,w8,w9,w10,w11 = phase
zero,one = R.constant(0),R.constant(1)
w0 = alpha-2*w4-2*w7
w3 = gamma+y*w4-2*w5+2*w6
w1 = x*alpha-2*y*w5+2*w8-g
w2 = w1+y*gamma-2*w8+2*w9-beta
theta = (w0,w1,w2,w3,*phase)
mark,tangent,left,right = (0,1,-1,0),(0,1,1,0),(1,0,0,0),(0,0,0,1)


def evaluate_coefficient(value):
    return value.compose(x,y,one,zero,zero)


def sources():
    rows = [[evaluate_coefficient(v) for v in row] for row in native.frame()]
    matrix = [[zero]*12 for _ in range(12)]
    for (i,j),coefficients in zip(combinations(range(12),2),native.kernel()):
        q = sum((evaluate_coefficient(z)*v for z,v in zip(coefficients,theta)),zero)
        matrix[i][j],matrix[j][i] = q,-q
    def word(p,q):
        return [sum((t*z*rows[i*4+j][k] for i,t in enumerate(p) for j,z in enumerate(q)),zero)
                for k in range(12)]
    def pair(p,q):
        return sum((a*b*matrix[i][j] for i,a in enumerate(p) for j,b in enumerate(q) if a and b),zero)
    return word,pair


def sym(p):
    return list(p[:6])+[zero]*6


def alt(p):
    return [zero]*6+list(p[6:])


def unit(j):
    return [one*int(i==j) for i in range(12)]


def quadrics():
    data = json.loads(native.DATA.with_name('scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
    names = tuple('v'+str(i) for i in range(12))+('x','y','t')
    src = fmpq_mpoly_ctx.get(names)
    texts = data['known_six_quadrics']+[r['quadric'] for r in data['records']]+[data['reflected_quadric']]
    return [fmpq_mpoly(s,src).compose(*theta,x,y,2*one) for s in texts]


def verify():
    word,pair = sources()
    key = unit(9)
    assert word(mark,mark)==[zero]*12 and word(mark,tangent)==[4*f for f in key]
    assert word(tangent,mark)==[-4*f for f in key]
    for z,val in [(left,alpha),(right,gamma),(mark,zero),(tangent,zero)]:
        w = word(tangent,z)
        assert pair(key,sym(w))==pair(key,alt(w))==val
    assert [pair(unit(i),key) for i in range(6)]==[
        -alpha/2,(-x*alpha+beta-y*gamma)/2,-gamma/2,-gamma/2,alpha/2,zero]
    va,vd = word(mark,left),word(mark,right)
    four = (sym(va),alt(va),sym(vd),alt(vd))
    pattern = ((0,0,1,-1),(0,0,-1,-1),(-1,1,0,0),(1,1,0,0))
    assert [[2*pair(p,q) for q in four] for p in four]==[[i*beta for i in line] for line in pattern]
    square = word(tangent,tangent)
    assert [pair(square,p) for p in four]==[-4*alpha,4*alpha,-4*gamma,4*gamma]
    assert all(not pair(key,p) for p in (*four,square))

    H = fmpq_mpoly_ctx.get(('x','y','g','h','z4','z5','z6','z7','z8','z9','z10','z11'))
    X,Y,G,h,*z = H.gens()
    Z,O = H.constant(0),H.constant(1)
    closed = lambda f:f.compose(Z,O,Z,G,*z,X,Y)
    residual = [closed(pair(square,unit(i)))+h*closed(pair(key,unit(i))) for i in range(12)]
    assert residual[0]==-8*z[0] and residual[2]==-8*z[1]
    zfirst = [Z,Z,z[2],z[3],z[4],z[5],z[6],z[7]]
    first = [q.compose(X,Y,G,h,*zfirst) for q in residual]
    assert first[8]==-16*z[4]-G*h/4+6*G
    zsol = [Z,Z,z[2],z[3],G*(24-h)/64,z[5],z[6],z[7]]
    assert first[1].compose(X,Y,G,h,*zsol)==-4*G-h/2
    zsol[4] = G*(3+G)/8
    Q = [closed(f).compose(X,Y,G,-8*G,*zsol) for f in quadrics()]
    f = G**2+4*G-8*z[5]-1
    w = Y*G*(G+1)-4*z[7]
    assert Q[0]==z[2]*(G+1)*(3*G+1)/2
    assert Q[1]==z[2]*G*(G+1)
    assert Q[2]==G*(G+1)*f/8 and Q[5]==G*(G-1)*f/8
    assert Q[3]==G*(G-1)*w/8 and Q[4]==(G-1)*(3*G-1)*w/16
    zs = list(zsol)
    zs[2],zs[5],zs[7] = Z,(G**2+4*G-1)/8,Y*G*(G+1)/4
    pol = [s.compose(X,Y,G,h,*zs) for s in Q]
    assert pol[7]==-(7*G**2-8*G+5)/24
    assert pol[8]==-(G-1)*(7*G-5)/32 and pol[9]==-(G-1)*(17*G-11)/64
    assert pol[7].gcd(pol[8]).gcd(pol[9]).is_constant()
    for special,scalar in [(1,-1),(-1,-5)]:
        gs = O*special
        zs[2] = z[2] if special==-1 else Z
        zs[5] = (gs**2+4*gs-1)/8
        zs[7] = z[7] if special==1 else Z
        assert 6*Q[7].compose(X,Y,gs,h,*zs)==scalar
    print('PASS: on every first-form t^2=4 AS fibre the genuine tangent product v m^2 is nonzero.')


if __name__=='__main__':
    verify()
