"""All coefficient lines at R=-1, tu=k+1, with both pairings nonzero."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange

x,Y,Z = sp.symbols("x Y Z")
base = {R:-1,f:1,o:1,r:1}
squares = {Y:(x-t)/2,Z:((t**2+4)/x-t)/2}
keys = (a,b,c,g,i,l,m,p)
reordered = [7,20,9,21,17,11,3,23,22,5,4,13,6,10,19,1,8,15,2,12,0,18,14,16]


def coefficients(T,y,z,D):
    U = (y-z)/(T*y)
    mixed = -z/y
    e = (D-T/2)/(y*(y-z))
    return {**base,t:T,u:U,k:mixed,beta:(T+2*y)/U,gamma:(T+2*z)/U,
            c:T/2+y,i:T/2+z,d:D,
            a:1/U-(y**2-1)*e,b:mixed/U+(y*z-1)*e,g:mixed**2/U-(z**2-1)*e,
            l:1/U+y**2*(y**2-1)*e,m:1/U+y**2*(y*z-1)*e,p:1/U+y**2*(z**2-1)*e}


def moment():
    support = {**base,k:t*u-1}
    ee,cc = E.subs(support),C.subs(support)
    col = h.col_join(sp.Matrix([s0])).subs(support)
    seq = [sp.eye(5)[:,4],(ee.inv()*col).applyfunc(sp.factor)]
    for _ in range(3):
        seq.append((ee.inv()*(ee.T*seq[-2]+cc*seq[-1])).applyfunc(sp.factor))
    M = (seq[0].T*ee*seq[4]-seq[3].T*ee*seq[1])[0]
    F = beta*gamma*u**2-4*(t*u-1)*beta-4*gamma-4+3*t**2
    quotient = sp.factor((M-2*(gamma+(t*u-1)*beta-t**2)**2)/F)
    assert sp.denom(quotient)==8*u**2


def recover():
    vals = coefficients(t,squares[Y],squares[Z],d)
    vals = {key:sp.factor(w) for key,w in vals.items()}
    sub = {key:vals[key] for key in (R,f,k,o,r,beta,gamma,u,t)}
    def ev(mat):
        return mat.subs(sub,simultaneous=True).applyfunc(sp.factor)
    ee,cc,vv,col = ev(E),ev(C),ev(v),ev(h.col_join(sp.Matrix([s0])))
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    top = (S-vv*vv.T/vals[u]).row_join(col[:4,:]).col_join(col.T)
    raw = ((top-cc)*ee.inv()*top-ee.T).applyfunc(sp.factor)
    assert raw.subs(vals,simultaneous=True).applyfunc(sp.factor).is_zero_matrix
    units = [t,x,x-t,t**2+4-x**2,t**2+4-t*x]
    allowed = {sp.Poly(w,t,x).monic().as_expr() for w in units}
    for w in [*raw,*vals.values()]:
        assert all(sp.Poly(q,t,x).monic().as_expr() in allowed for q,_ in sp.factor_list(sp.denom(w))[1])
    nums = [sp.Poly(sp.fraction(w)[0],*keys,d).as_expr() for w in raw if w]
    targets = [sp.expand(sp.fraction(sp.factor(key-vals[key]))[0]) for key in keys]
    H = (t-x)**2+4
    assert sp.expand(t*H-(t*H-8*x)-8*x)==0
    for order,extra in [(range(len(nums)),t*H-8*x),(reordered,H)]:
        factors = "ideal("+",".join(encode(sp.expand(w)) for w in [*units,extra])+")"
        src = 'ring S=(0,t,x),(a,b,c,g,i,l,m,p,d),dp;option(redSB);\n'
        src += "ideal J="+",".join(encode(nums[j]) for j in order)+";\n"
        src += "ideal F="+",".join(encode(w) for w in targets)+";\n"
        src += '''matrix M=lift(J,F);
if(size(ideal(matrix(J)*M-matrix(F)))){ERROR("coefficient lift");}
int j,k;poly w;number den;
ring B=0,(t,x),dp;
'''
        src += "ideal units="+factors+";int z;poly D;setring S;\n"
        src += '''for(j=1;j<=nrows(M);j++){for(k=1;k<=ncols(M);k++){w=M[j,k];while(w!=0){
  den=denominator(leadcoef(w));setring B;D=imap(S,den);
  for(z=1;z<=size(units);z++){while(reduce(D,std(ideal(units[z])))==0){D=D/units[z];}}
  if(deg(D)>0){ERROR("unverified special denominator");}
  setring S;w=w-lead(w);
}}}
'''
        run_singular(src,"VERIFIED ALL LINE PARAMETERS")


def exchanges():
    # The base t(Y+Z)=2(1-YZ) is integral; these identities extend wherever
    # the displayed coefficient and exchange denominators are units.
    T = 2*(1-Y*Z)/(Y+Z)
    def tensor(T,y,z,D):
        vals = {key:sp.factor(w) for key,w in coefficients(T,y,z,D).items()}
        return native_tensor(off,vals[beta],vals[gamma],-1,vals)
    W = tensor(T,Y,Z,d)
    mixed = -Z/Y
    for target,perm,scale,sign in [
        (tensor(-T,1/Y,1/Z,-d),[1,0,2,3],[-1,-1,mixed,1],-1),
        (tensor(T,Z,Y,d),[0,1,3,2],[1/mixed,1,1,1],1),
    ]:
        assert (exchange(W,perm,scale,sign)-target).applyfunc(sp.factor).is_zero_matrix


if __name__=="__main__":
    moment()
    recover()
    exchanges()
    print("PASS: both-pairing opposite balanced support, all coefficient lines and both graded exchanges")
