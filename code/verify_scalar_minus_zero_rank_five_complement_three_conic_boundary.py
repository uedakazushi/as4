"""Hilbert obstructions on the three-entry conics, over rational function fields."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,check_dimension,d,g,gamma,i,l,m,native_columns,p,t,u,
)
from verify_scalar_minus_zero_rank_five_complement_three_entry import (
    factors,field_data,known_action,orbit,support,
)


def coefficient_values(ratio,self_pair,bb,gg):
    """Recover the symmetric coefficients at a point of the conic."""
    H = ratio**2+1
    L = (ratio-1)**2*self_pair**2-1
    bv = 2*(ratio**2+(ratio-1)**2*self_pair**2)/(H*self_pair**2)
    gv = H/(2*self_pair**2)
    ep,cp,col = field_data({R:ratio,u:self_pair,t:1/self_pair,beta:bv,gamma:gv})
    X,Y = known_action(ep,orbit(ep,cp,col,3),col,self_pair,2)
    right = factors(X[2:,:].inv())
    Z = factors(X[:2,:]*right)
    Y = factors(Y*right)
    upper = sp.Matrix([[1/self_pair-4*gg*L/H**2,bb],[bb,gg]])
    cross = factors(Y[:2,:]-upper*Z)
    lower = factors(Y[2:,:]-cross.T*Z)
    S = upper.row_join(cross).col_join(cross.T.row_join(lower))
    assert sp.cancel(S[0,3]-S[1,2])==0
    values = {**support,a:S[0,0],b:S[0,1],c:S[0,2],d:S[0,3],g:S[1,1],
              i:S[1,3],l:S[2,2],m:S[2,3],p:S[3,3],
              t:1/self_pair,u:self_pair,beta:bv,gamma:gv}
    return values


def relations(ratio,self_pair,bb,gg,parameters):
    values = coefficient_values(ratio,self_pair,bb,gg)
    return native_columns(sp.Matrix([[0,1],[1,0]]),values[beta],values[gamma],ratio,values,parameters)


if __name__=="__main__":
    for sign in (1,-1):
        uu = sign/(R-1)
        gg = -(uu*(R**2-1)*b**2+(R**2+1)*b)/2
        H = R**2+1
        assert sp.cancel(uu*(R**2-1)*H**2*b**2+H**3*b+2*H**2*gg)==0
        check_dimension(relations(R,uu,b,gg,[R,b]),FractionField([R,b]),4,37)
    check_dimension(relations(sp.Integer(-1),u,0,0,[u]),FractionField([u]),5,60)
    print("PASS: the vanishing conic coefficient and the origin section at ratio minus one are excluded")
