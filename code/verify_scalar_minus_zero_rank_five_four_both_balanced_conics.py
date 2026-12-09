"""Specialization-safe conic charts for the nonresonant balanced residual."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_four_both_balanced_squares import (
    K,R,a,b,c,d,den,eta,g,i,k,l,m,p,q,scaled_residual,time_squared,
)
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,f,gamma,native_tensor,o,r,t,u
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange

h = k-1
B = K*q-2
C = (R**2+1)*h
A = 2*R**2*k*B-C*h
J = 2*R**2*k*B+C
Jp = 2*R**2*B-C
exception = (2-C/(2*R**2*k))/K


def general():
    n,s = d-sp.Rational(1,2),i-eta/2
    H = (R-1)**2/(4*time_squared)
    conic = A*(n**2+H)-2*B*s**2+8*K*(R**2+1)*H*s/(R**2-1)
    vals = {p:1/K+(R*A*n-A*h*(R**2-1)/(4*K)-C*s)/J,
            g:k**2/K+(R*A*n+A*h*(R**2-1)/(4*K)+C*s)/Jp}
    vals[l] = 1/K+2*B*(vals[p]-1/K)/A
    vals[a] = 1/K+2*B*(vals[g]-k**2/K)/A
    w,v = sp.Matrix([[-1,1/R,-k,1/R]]),sp.Matrix([1,k,1,1])
    rhs = (w*v)[0]*v.T/K-(sp.Matrix([k*q,eta,q,eta])-v).T/(1-R)
    vals[b] = (vals[g]+i)/R-k*d-rhs[1]
    vals[m] = ((i+vals[p])/R-d-rhs[3])/k
    vals[c] = ((vals[b]+d)/R-vals[a]-rhs[0])/k
    assert sp.factor(sp.discriminant(conic.subs(d,sp.Rational(1,2)),i)+4*J*Jp/((R+1)**2*time_squared))==0
    return conic,vals


def special():
    pc = (R**2*k**2-1)/((R**2-1)*K)
    mc = -(R**2*k**2-2*R**2*k-R**2+k**2+2*k-1)/(2*k*(R**2-1)*K)
    z = (p-pc)-R*k*(m-mc)
    conic = (p-pc)**2-R**2*k**2*(m-mc)**2+R**2*h**2/4
    return conic,{
        l:pc/k**2+(p-pc)/(R**2*k**2),i:k*(R**2*h+2)/(2*K)-k*z/K,
        g:k**2/K+2*k**2*z/K**2,d:sp.Rational(1,2)+z/(R*K),
        c:(2*R**2*k-k+1)/(2*R**2*k*K)-z/(R**2*k*K),
        b:k/K-2*k*z/(R*K**2),a:1/K+2*z/(R**2*K**2),
    }


def check_row():
    coords = (a,b,c,d,g,i,l,m,p)
    vals = {t:t,u:K/t,k:k,beta:t**2*q/K,gamma:t**2*eta/K,f:1,o:1,r:1}
    native = native_tensor(off,vals[beta],vals[gamma],R,{**vals,**{x:t*x for x in coords}})
    swapped = {k:1/k,q:k*q,t:-t,a:k*l,b:m,c:k*c,d:d,g:p/k,i:i/k,l:k*a,m:b,p:g/k}
    target = native.xreplace(swapped)
    assert (exchange(native,[1,0,2,3],[-1,-1,k,1],-1)-target).applyfunc(sp.cancel).is_zero_matrix


def verify_chart(raw,pole):
    if pole:
        params = (R,k)
        coords = (a,b,c,d,g,i,l,m,p)
        conic,vals = special()
        raw = raw.subs(q,exception)
        units = [R,k,K,h,R-1,R+1,R**2+1]
    else:
        params = (R,k,q)
        coords = (a,b,c,g,l,m,p,d,i)
        conic,vals = general()
        units = [R,k,K,R-1,R+1,B,A,J,Jp,k*q-1,sp.fraction(time_squared)[1]]
    factors = {sp.Poly(x,*params).monic().as_expr() for unit in units
               for x,_ in sp.factor_list(unit)[1]}
    def numerator(expr):
        num,div = sp.fraction(sp.factor(expr))
        assert all(sp.Poly(x,*params).monic().as_expr() in factors for x,_ in sp.factor_list(div)[1])
        return sp.Poly(num,*coords).as_expr()
    equations = [numerator(e) for e in raw]
    graph = [numerator(e) for e in [conic,*[key-value for key,value in vals.items()]]]
    # The graph is a monic basis after division by these leading units.
    for poly in graph:
        coefficient = sp.Poly(poly,*coords).LC()
        assert all(sp.Poly(x,*params).monic().as_expr() in factors for x,_ in sp.factor_list(coefficient)[1])
    def join(seq):
        return ",".join(encode(expr) for expr in seq)
    source = f"ring S=(0,{join(params)}),({join(coords)}),lp;option(redSB);\n"
    source += "ideal raw="+join([e for e in equations if e!=0])+";\n"
    source += "ideal graph="+join(graph)+";\n"
    source += '''ideal G=std(graph);
if(size(reduce(raw,G))){ERROR("graph violates original residual");}
matrix M=lift(raw,graph);
if(size(ideal(matrix(raw)*M-matrix(graph)))){ERROR("invalid lift");}
int row,col;poly w;number divisor;
'''
    source += f"ring U=0,({join(params)}),dp;ideal units={join([sp.Poly(factor,*params).clear_denoms()[1].as_expr() for factor in sorted(factors,key=str)])};\n"
    source += '''int z;poly D;setring S;
for(row=1;row<=nrows(M);row++){for(col=1;col<=ncols(M);col++){w=M[row,col];while(w!=0){
  divisor=denominator(leadcoef(w));setring U;D=imap(S,divisor);
  for(z=1;z<=size(units);z++){while(reduce(D,std(ideal(units[z])))==0){D=D/units[z];}}
  if(deg(D)>0){print(D);ERROR("uncertified specialization");}
  setring S;w=w-lead(w);
}}}
'''
    run_singular(source,"VERIFIED CONIC CHART")


if __name__=="__main__":
    swap = {k:1/k,q:k*q}
    for expr in [K*eta-2*k+A/2,J.xreplace(swap)-Jp/k,Jp.xreplace(swap)-J/k,
                 eta.xreplace(swap)-eta/k,time_squared.xreplace(swap)-time_squared,
                 den.subs({k:1,q:1}),J.subs(q,exception),
                 Jp.subs(q,exception)+C*K/k,
                 time_squared.subs(q,exception)+4*R**2*K**2/((R+1)**2*h**2)]:
        assert sp.factor(expr)==0
    check_row()
    residual = scaled_residual(time_squared)
    verify_chart(residual,True)
    verify_chart(residual,False)
    print("PASS: smooth affine conics at all nonresonant bases, including both exceptional projections")
