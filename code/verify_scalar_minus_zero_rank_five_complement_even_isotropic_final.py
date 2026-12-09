"""Verify the four planes and graded orbits on both even isotropic families."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_even_isotropic import D, graph, relation_columns
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_planes, vector


r,u = sp.symbols("r u")
swap = sp.Matrix([[0,1],[1,0]])
x,y,p,q = sp.eye(4).tolist()
z,partner = [0,0,1,1],[0,0,-1,1]
points = [x,y,p,q,z,partner,partner,x]


def chart(opposite):
    if opposite:
        return graph(u*D,D+u*swap,-D+u*swap,-1)
    t = 2*r/((1+r)*(1+u**2))
    X = t*sp.Matrix([[-u,1],[1,u]])
    return graph(X,r*(1-r)*D/(1+r)+u*X,-(1-r)*D/(1+r)+u*X,r)


def evaluation(C,point,left=True):
    return sp.Matrix(4,6,lambda i,j:sp.factor(sum(
        point[k]*C[4*k+i if left else 4*i+k,j] for k in range(4))))


def verify_ranks(G,opposite):
    C = relation_columns(G)
    domain = GaussianMultivariateFunctionField(u) if opposite else GaussianMultivariateFunctionField(r,u)
    blocks = ([2,-2,2,2],[2,-2,2,2]) if opposite else (
        [-2*(u+1),-2*(u-1),-2*(u-1),2*(u+1)],
        [-2*(u-1),2*(u+1),2*(u+1),2*(u-1)])
    dets = [8,8] if opposite else [-8*(1+u**2)]*2
    check_planes(domain,[vector(row,domain) for row in C.tolist()],points,blocks,dets)

    mats = [evaluation(C,v,left) for v in (x,y,z,partner) for left in (True,False)]
    mats += [evaluation(C,v).col_join(evaluation(C,w)) for v,w in
             ((x,y),(p,q),(y,partner),(z,x))]
    rows = [(1,2,3)]*2+[(0,2,3)]*2+[(0,1,2)]*4+[
        (1,2,3,4,6),(0,1,2,3,4),(0,2,3,4,5),(0,1,2,6,7)]
    pair = (0,3) if opposite else (2,3)
    cols = [pair+(4,),pair+(5,),(0,1,5),(0,1,4),pair+(4,),(0,1,4),
            (0,1,5),pair+(5,),(0,1,2,4,5),(0,1,2,4,5),(0,1,2,3,5),(0,1,2,3,4)]
    units = {u} if opposite else {r,r+1,r-1,u**2+1}
    def residual(matrix,rr,cc):
        num,den = sp.factor(matrix.extract(rr,cc).det(method='domain-ge')).as_numer_denom()
        assert num and all(f in units for f,e in sp.factor_list(den)[1])
        return {f for f,e in sp.factor_list(num)[1]}-units
    for index,(mat,rr,cc) in enumerate(zip(mats,rows,cols)):
        if opposite or index not in (8,9):
            assert not residual(mat,rr,cc)
        else:
            sign = 1 if index==8 else -1
            assert residual(mat,rr,cc)=={u+sign}
            assert residual(mat,rr,(0,1,3,4,5))=={u-sign}


def verify_orbits(G,opposite):
    parameter = G[0,0] if opposite else G[1,1]/(1+G[0,1])
    assert sp.factor(parameter-u)==0
    for e in (0,1):
        for c in (0,1):
            perm = sp.kronecker_product(swap**e,swap**c*D**e)
            H = (perm*G*perm.inv()).applyfunc(sp.factor)
            recover = H[0,0] if opposite else H[1,1]/(1+H[0,1])
            expected = (-1)**(e if opposite else e+c)*u
            assert sp.factor(recover-expected)==0
            target = G.xreplace({u:expected,r:1/r if c else r})
            j = 3 if opposite else 2
            assert sp.factor(target[0,j]/H[0,j])==(-1)**c
            scaled = sp.diag((-1)**c,(-1)**c,1,1)
            assert all(sp.factor(entry)==0 for entry in scaled*H*scaled.inv()-target)


if __name__=="__main__":
    for opposite in (False,True):
        matrix = chart(opposite)
        verify_ranks(matrix,opposite)
        verify_orbits(matrix,opposite)
    print("PASS: four-plane filtration at every even isotropic coefficient and all graded orbit actions")
