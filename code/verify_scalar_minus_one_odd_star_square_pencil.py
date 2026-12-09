"""Semisimple triple eigenspace with the two pure directions Q and t²."""
from itertools import combinations_with_replacement, product

import sympy as sp
from verify_scalar_minus_one_odd_remaining_rank_five import signs


a,b,c,d,e,f,g,h,i,j,k,l,m,n,o=vals=sp.symbols("a:o")
skew=[(1,2),(2,0),(0,1),(0,3),(1,3),(2,3)]
sym=list(combinations_with_replacement(range(4),2))


def native(q):
    forms=[sp.zeros(4) for _ in range(5)]
    for j0 in range(3):
        forms[j0][3,j0]=forms[j0][j0,3]=1
    forms[3][:3,:3]=q
    forms[4][3,3]=1
    gram=sp.zeros(5)
    for z,(r,s) in zip(vals,combinations_with_replacement(range(5),2)):
        gram[r,s]=gram[s,r]=z
    ch=sp.Matrix([[F[r,s] for F in forms] for r,s in sym])
    table=ch*gram*ch.T

    def coeff(r,s,u,v):
        return table[sym.index(tuple(sorted((r,s)))),sym.index(tuple(sorted((u,v))))]

    def odd(r,s,u,v):
        return signs.get((r,s,u,v),0)*(int(r==3)-int(s==3)+int(u==3)-int(v==3))

    curve=sp.Matrix([[coeff(r,v,s,u)-coeff(r,u,s,v) for u,v in skew] for r,s in skew])
    ker=sp.Matrix([[sp.Rational(odd(r,s,u,v)+odd(s,r,u,v),2) for u,v in skew] for r,s in sym])
    rows=list(ch.T.rref()[1])
    ker=ch[rows,:].inv()*ker[rows,:]
    assert ker[:3,:3]==-sp.eye(3) and ker[3:,:].is_zero_matrix and ker[:,3:].is_zero_matrix
    M=gram.row_join(ker).col_join(ker.T.row_join(curve))
    return M,curve


def pivot(M,r,s):
    return (M-M[:,s]*M[r,:]/M[r,s]).applyfunc(sp.factor)


def main():
    q1=sp.diag(1,0,0)
    q2=sp.Matrix([[0,1,0],[1,0,0],[0,0,0]])
    q3=sp.eye(3)
    M,K=native(q1)
    w=sp.Matrix([0,k,-h])
    assert K[:3,:3].is_zero_matrix and K[:3,3:]==w*sp.Matrix([[1,0,0]])
    R=M
    for idx in range(3):
        R=pivot(pivot(R,idx,idx+5),idx+5,idx)
    assert R[[3,4],[3,4]]==sp.Matrix([[m,n],[n,o]])
    assert R[3,8]==0 and R[4,8]==i*k-h*l
    assert R[8,8]==a-n+f*k*k-2*g*h*k+h*h*j and R[9:11,9:11]==sp.Matrix([[f,g],[g,j]])
    M,K=native(q2)
    assert K[:3,3:]==sp.Matrix([[-k,0,0],[0,k,0],[d,-h,0]])
    R=M.subs(k,0)
    for r,s in ((0,5),(5,0),(1,6),(6,1)):
        R=pivot(R,r,s)
    idx=[2,3,4,7,8,9,10]
    assert R[idx,idx]==sp.Matrix([[j,0,l,-1,0,0,0],[0,m,n,0,0,0,0],
                                   [l,n,o,0,0,0,0],[-1,0,0,m,d,-h,0],
                                   [0,0,0,d,a,b-n,c],[0,0,0,-h,b-n,f,g],
                                   [0,0,0,0,c,g,j]])
    M,K=native(q3)
    assert K[:3,:3]==-m*sp.eye(3) and K[:3,3:]==sp.Matrix([[0,-k,h],[k,0,-d],[-h,d,0]])
    q=sp.Matrix([[a,b,c],[b,f,g],[c,g,j]])-n*sp.eye(3)
    vec=sp.Matrix([e,i,l])
    R=M.subs({d:0,h:0,k:0})
    for p in (5,6,7,3):
        R=pivot(R,p,p)
    idx=[0,1,2,4]
    small=(q+(n+1/m)*sp.eye(3)).row_join(vec).col_join(vec.T.row_join(sp.Matrix([[o-n*n/m]])))
    assert (R[idx,idx]-small).applyfunc(sp.factor).is_zero_matrix


if __name__=="__main__":
    main()
    print("PASS: the three original ternary ranks, skew columns and constant Schur blocks")
