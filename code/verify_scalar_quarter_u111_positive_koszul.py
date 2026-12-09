"""Perfect pairings and the complete Koszul family on squarefree U111 positive points."""
from itertools import product

from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_positive_phase_graph import marked_chart
from verify_scalar_quarter_u111_main_nil_pairings import word

R = fmpq_mpoly_ctx.get(('t','i','a','x'))
t,i,a,x = R.gens()
O,Z = R.constant(1),R.constant(0)
g = x-a
d = 2*a**3-x*a*a+1
other = a*g*g-4
C0 = -a*g
T = t*t+(i-1)*a*g*t-i*(2*a**4-3*a**3*x+a*a*x*x+3*a-x)
G = i*i+1


def reduce(q):
    return q%T%G


def norm(q):
    return reduce(T.resultant(q,0))


def four_tensor():
    _,_,matrix,_,_ = marked_chart(False)
    phase_u = a*g*t-g*(a**3*(-1-i)+a*a*x-i)
    def coefficient(q):
        assert not q or q.degrees()[4]<=1
        return reduce(sum((b*a**(1-m)*a**j*x**k*i**l*phase_u**h*t**m
                           for (j,k,l,h,m),b in q.to_dict().items()),Z))
    actual = [[coefficient(q) for q in row] for row in matrix]
    basis = ((Z,Z,O,Z),(O,a,C0,C0),(Z,Z,Z,O),(Z,O,Z,Z))
    Y = 1-a*C0
    def entry(q):
        return sum((b*x**j*Y**k*a**(1-k) for (j,k),b in q.to_dict().items()),Z)
    words = [[sum((p0*p1*entry(word(j,k)[l]) for j,p0 in enumerate(p)
                   for k,p1 in enumerate(r) if p0 and p1),Z)*(1 if l<6 else i)
              for l in range(12)] for p,r in product(basis,repeat=2)]
    return [[reduce(sum((f*h*actual[j][k] for j,f in enumerate(p)
                          for k,h in enumerate(r) if f and h),Z))/a**4
             for r in words] for p in words]


def verify():
    table = four_tensor()
    def W(k,l,m,n):
        return table[4*k+l][4*m+n]
    def unit(j):
        return [O*int(k==j) for k in range(4)]
    def colon(n,xv):
        return [[reduce(sum((W(n,j,r,k)*q for k,q in enumerate(xv) if q),Z))
                 for j in range(4)] for r in range(4)]
    def pairing(n,xv):
        return [[reduce(sum((W(n,k,r,j)*q for k,q in enumerate(xv) if q),Z))
                 for j in range(4)] for r in range(4)]
    def minor(q,r,s,j,k):
        return reduce(q[r][j]*q[s][k]-q[r][k]*q[s][j])
    def left(q,v):
        return [reduce(sum((v[k]*q[k][j] for k in range(4)),Z)) for j in range(4)]
    def right(q,v):
        return [reduce(sum((q[j][k]*v[k] for k in range(4)),Z)) for j in range(4)]

    U,V = colon(0,unit(1)),colon(2,unit(1))
    F = U[1][1]
    assert norm(F)==16*a*a*d**4 and V[1][1]==-F
    assert U[2][3]==4*a*d and V[3][0]==-4*a*d
    E0 = [Z,-U[3][1]*U[2][3],U[3][1]*U[1][3]-F*U[3][3],F*U[2][3]]
    E1 = [V[3][1]*V[1][3]-V[1][1]*V[3][3],-V[1][3]*V[3][0],Z,V[1][1]*V[3][0]]
    E0,E1 = [reduce(q) for q in E0],[reduce(q) for q in E1]
    assert left(U,unit(0))==left(U,E0)==right(U,unit(2))==[Z]*4
    assert minor(U,1,2,1,3)==reduce(F*4*a*d)
    assert left(V,unit(0))==left(V,unit(2))==right(V,E1)==[Z]*4
    assert minor(V,1,3,0,1)==reduce(-V[1][1]*V[3][0])
    gate = -2**18*a**14*d**12*other**2
    Cx,Cv = colon(0,E0),colon(2,unit(0))
    assert left(Cx,unit(1))==left(Cx,unit(2))==[Z]*4
    assert norm(minor(Cx,0,3,2,3))==gate
    assert left(Cv,unit(0))==left(Cv,unit(1))==[Z]*4
    assert norm(minor(Cv,2,3,0,3))==-64*a**8
    P,Q = pairing(0,unit(2)),pairing(2,E1)
    assert left(P,unit(1))==left(P,unit(2))==right(P,unit(0))==right(P,unit(1))==[Z]*4
    assert left(Q,unit(0))==left(Q,unit(1))==right(Q,unit(1))==right(Q,unit(2))==[Z]*4
    assert norm(minor(P,0,3,2,3))==-64*a**8
    assert norm(minor(Q,2,3,0,3))==gate
    print('PASS: both crossing pairings and the four full-degree colons give Koszul AS4 at every squarefree U111 (+,+) point.')


if __name__=='__main__':
    verify()
