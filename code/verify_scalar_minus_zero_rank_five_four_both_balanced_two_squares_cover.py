"""Cover all ordinary two-square bases and determine all slope-curve degenerations."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import A,B,J,Jp,K,R,eta,k,q,time_squared
from verify_scalar_minus_zero_rank_five_four_both_balanced_torus import center,product,slope2
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    a,b,beta,c,d,f,g,gamma,i,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off

I = sp.I
y,H,X,V = sp.symbols("y H X V")
S = R**2*k+y**2
q0 = (R**2+1)*K/(2*S)
a0 = 2*R*(y**2-k)
b0 = (R**2+1)*(k-1)*y
num = 2*R*y**2*(X-1)+(R**2+1)*y*(X+1)
den = 2*R*(X-1)+(R**2+1)*y*(X+1)
P = (R+y)**2*X**2+2*(R**2-y**2+2)*X+(R-y)**2
Q = (R+y)**2*X**2+2*(2*R**2*y**2-R**2+y**2)*X+(R-y)**2


def zero(*exprs):
    for expr in exprs:
        assert sp.simplify(sp.factor(expr))==0


def generic_cover():
    zero(eta.subs(q,q0)-y**2*q0,
         time_squared.subs(q,q0)*(a0**2-b0**2)+4*(R-1)**2*S**2,
         num.diff(X)*den-num*den.diff(X)-4*R*y*(R**2+1)*(y**2-1),
         ((X-1)*a0-(X+1)*b0).subs(k,num/den))
    mixed = (num/den).subs(X,H**2)
    time = (2*I*(R-1)*S*H/(a0+b0)).subs(k,mixed)
    zero(time**2-time_squared.subs(q,q0).subs(k,mixed),
         mixed.xreplace({y:-y,H:1/H})-mixed,time.xreplace({y:-y,H:1/H})-time,
         slope2.subs(q,q0).subs(k,num/den)*Q-R**2*y**2*P)
    # Even when S vanishes at k=1, the cleared projection factors are nonzero there.
    for expr,coefficient in zip((A,B,J,Jp),(4*R**2,2,4*R**2,4*R**2)):
        zero((S*expr.subs(q,q0)).subs(k,1)-coefficient*(1-y**2))
    col = {R:1/R,k:1/k,q:eta}
    row = {k:1/k,q:k*q}
    zero(eta.xreplace(col)-q,eta.xreplace(row)-eta/k)


def branch_points():
    zero(sp.discriminant(P,X)-16*(R**2+1-y**2),
         sp.discriminant(Q,X)-16*R**2*y**2*((R**2+1)*y**2-R**2),
         sp.resultant(P,Q,X)-16*(R**2-y**2)**2*(R**2+1)**2*(y**2-1)**2,
         (P/Q).subs(y,R)-(R**2*X+1)/(R**2*(X+R**2)),
         (P/Q).subs(y,-R)-(X+R**2)/(R**2*(R**2*X+1)))


def equal_squares():
    sub = q0.subs(y,1)
    time = 2*(R**2*k+1)/((R+1)*(k-1))
    top = (3*R**2-1)*k+R**2+1
    bot = (R**2+1)*k+3-R**2
    mixed = (R**2+1+(R**2-3)*V**2)/((R**2+1)*V**2-3*R**2+1)
    zeta = (R**2-V**2)/(2*(R**2-1)**2*(V**2+1))
    middle = (R**2+1)*(V**2+1)
    changes = {k:mixed,q:sp.factor(sub.subs(k,mixed))}
    zero(center.xreplace(changes)-zeta*(R**2+1)*(V**2-1),
         product.xreplace(changes)-zeta**2*(middle+4*R*V)*(middle-4*R*V),
         4*(R+1)*zeta*time.subs(k,mixed)-1)
    zero(time_squared.subs(q,sub)-time**2,slope2.subs(q,sub)-top/bot,
         top.diff(k)*bot-top*bot.diff(k)+4*(R**2-1)**2,
         (top-V**2*bot).subs(k,mixed),
         sub.subs(k,mixed)-(R**2+1)*(V**2-1)/((R**2-1)*(V**2+1)),
         time.subs(k,mixed)-(R-1)**2*(R+1)*(V**2+1)/(2*(R**2-V**2)))


def opposite_time():
    scaled = (a,b,c,d,g,i,l,m,p,t,u)
    vals = {key:key for key in (*scaled,R,f,k,o,r,beta,gamma)}
    native = native_tensor(off,beta,gamma,R,vals)
    signs = (-1,-1,1,1)
    def reverse(row,col):
        j,h = divmod(row,4)
        v,w = divmod(col,4)
        return -signs[j]*signs[h]*signs[v]*signs[w]*native[4*h+j,4*w+v]
    changed = native.xreplace({key:-key for key in scaled})
    assert (changed-sp.Matrix(16,16,reverse)).applyfunc(sp.expand).is_zero_matrix


if __name__=="__main__":
    generic_cover()
    branch_points()
    equal_squares()
    opposite_time()
    print("PASS: all two-square bases, both time signs, slope covers, discriminants, shared-root fibers and the opposite-algebra sign involution")
