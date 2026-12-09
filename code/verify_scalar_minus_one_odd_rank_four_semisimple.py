"""Two double eigenspaces and one commutator. Native ranks and multiplication tables."""
from itertools import combinations_with_replacement, product

import sympy as sp


h,t,u,v = sp.symbols("h t u v")
us = sp.symbols("u:4")
A,B,C,D,E,F,G,H,I = caps = sp.symbols("A:I")
eps = sp.Matrix([[0,1],[-1,0]])
J = sp.kronecker_product(eps,eps)
pairs = list(product(range(2),range(2,4)))
skew = pairs+[(0,1),(2,3)]
sym = list(combinations_with_replacement(range(4),2))


def native(ru,rp):
    forms = [sp.zeros(4) for _ in range(5)]
    for pos,(a,b) in enumerate(pairs):
        forms[pos][a,b] = forms[pos][b,a] = 1
    for rank,first in ((ru,0),(rp,2)):
        if rank==1:
            forms[4][first,first] = 1
        elif rank==2:
            forms[4][first,first+1] = forms[4][first+1,first] = 1
    hankel = sp.Matrix(4,4,lambda i,j:caps[3*(i//2+j//2)+i%2+j%2])
    vec = sp.Matrix(us)
    gram = (hankel+h*J).row_join(vec).col_join(vec.T.row_join(sp.Matrix([[t]])))
    coords = sp.Matrix([[form[a,b] for form in forms] for a,b in sym])
    symblock = coords*gram*coords.T

    def coeff(a,b,c,d):
        return symblock[sym.index(tuple(sorted((a,b)))),sym.index(tuple(sorted((c,d))))]

    curve = sp.Matrix([[coeff(a,d,b,c)-coeff(a,c,b,d) for c,d in skew] for a,b in skew])
    cross = sp.zeros(5,6)
    cross[:4,:4] = J
    table = gram.row_join(cross).col_join(cross.T.row_join(curve))
    basis = sp.zeros(16,11)
    for row,(a,b) in enumerate(product(range(4),repeat=2)):
        basis[row,:5] = coords[sym.index(tuple(sorted((a,b)))),:]
    for pos,(a,b) in enumerate(skew):
        basis[4*a+b,5+pos] = 1
        basis[4*b+a,5+pos] = -1
    # Check the sign and scaling of the mixed block against the odd volume.
    even = sp.diag(gram,curve)
    odd = basis*(table-even)*basis.T
    for w in product(range(4),repeat=4):
        a,b,c,d=w
        sign = 0 if len(set(w))<4 else (-1)**sum(w[i]>w[j] for i in range(4) for j in range(i+1,4))
        assert odd[4*a+b,4*c+d]==sign*(int(a>=2)-int(b>=2)+int(c>=2)-int(d>=2))
    return gram,curve,basis*table


def residual(gram,curve):
    upper = J*gram[:4,:4]*J
    vec = J*gram[:4,4]
    result = sp.zeros(7)
    result[0,0:4], result[0,4] = vec.T,t
    result[1:5,:4],result[1:5,4] = sp.eye(4)-curve[:4,:4]*upper,-curve[:4,:4]*vec
    result[1:5,5:7] = curve[:4,4:6]
    result[5:7,0:4],result[5:7,4] = -curve[4:6,:4]*upper,-curve[4:6,:4]*vec
    result[5:7,5:7] = curve[4:6,4:6]
    return result


def pivot(m,row,col):
    return (m-m[:,col]*m[row,:]/m[row,col]).applyfunc(sp.factor)


def scalar_gates():
    gram,curve,_ = native(1,2)
    assert curve[:4,4:6]==sp.Matrix([[-us[2],-us[0]],[-us[3],us[1]],[0,-us[2]],[0,us[3]]])
    assert curve[4:,4:]==sp.Matrix([[0,-2*h],[-2*h,t]])
    gram,curve,_ = native(1,1)
    assert curve[:4,4:6]==sp.Matrix([[-us[2],us[1]],[-us[3],0],[0,us[3]],[0,0]])
    result = residual(gram,curve).subs(dict(zip(us,(0,1,1,0)))).subs(h,0)
    reduced = pivot(pivot(result,1,5),0,1)
    entries = {sp.expand(z) for z in reduced}
    assert all(z in entries or -z in entries for z in [I,E,F-H,2*(E*I-F*H),
                                                        1-A*I+B*H+D*F-E**2])


def binary():
    gram,curve,words = native(2,2)
    assert curve[:4,4:6]==sp.Matrix([[us[0],-us[0]],[us[1],us[1]],
                                     [-us[2],-us[2]],[-us[3],us[3]]])
    assert curve[4:,4:]==sp.Matrix([[t,-2*h],[-2*h,t]])
    diag = {**dict(zip(us,(u,0,0,v))),h:t/2}
    lamb = t-u*v/t
    r = sp.Matrix([u,0,0,-v])
    vec = sp.Matrix([u,0,0,v])
    small1 = (gram[:4,:4]-vec*vec.T/t).subs(diag)
    small2 = (curve[:4,:4]-r*r.T/t).subs(diag)
    proj = sp.diag(1,0,0,1)
    assert (small2-small1+2*lamb*J*proj).applyfunc(sp.factor).is_zero_matrix

    alpha,gamma = sp.symbols("alpha gamma")
    form = {A:alpha+u**2/t,B:0,D:0,E:t/2,F:0,G:1/C,H:0,I:gamma+v**2/t}
    # These six columns are the relations used in the multiplication table.
    rr = sp.zeros(16,6)
    for i,j,value in [(1,0,t),(14,0,t),(2,0,u),(13,0,v),
                       (4,1,t),(11,1,t),(8,1,u),(7,1,v),
                       (3,2,1),(6,2,-1/C),(12,3,1),(9,3,1/C),
                       (2,4,1-lamb),(8,4,1+lamb),(7,4,gamma),(13,4,-gamma),
                       (2,5,alpha),(8,5,-alpha),(7,5,1-lamb),(13,5,1+lamb)]:
        rr[i,j]=value
    subs = {**diag,**form}
    # All original columns are in this span, including alpha=0 or gamma=0.
    rows = [1,4,3,12,2,7]
    # Rational proof over the irreducible hypersurface, then a unit minor supplies all specializations.
    generic = {gamma:(1+lamb**2)/alpha}
    phys = words.subs(subs).subs(generic)
    row_m = rr.subs(generic)
    assert (phys-row_m*row_m[rows,:].inv()*phys[rows,:]).applyfunc(sp.factor).is_zero_matrix
    assert sp.factor(rr[rows,:].det().subs(generic)+2*t**2*lamb)==0

    zform = {**dict(zip(us,(u,0,0,v))),t:0,h:0}
    residual0 = pivot(pivot(residual(gram,curve).subs(zform),1,5),0,3)
    entries = {sp.expand(z) for z in residual0}
    for z in [B*v-F*u,-B*v-F*u,D*v-H*u,-D*v-H*u,
              (A*v*v-2*E*u*v+I*u*u)/u,-(A*v*v+2*E*u*v+I*u*u)/u,
              B*H-C*G+D*F-E*E+1]:
        assert sp.expand(z) in entries or -sp.expand(z) in entries
    cand = {A:A,B:0,C:C,D:0,E:0,F:0,G:1/C,H:0,I:-A*v*v/u**2}
    assert residual0.subs(cand).applyfunc(sp.factor).is_zero_matrix
    zwords = words.subs(zform).subs(cand)
    rows = [1,4,3,12,2,8]
    eta = sp.zeros(16,6)
    for k0,idx in enumerate(rows):
        eta[idx,k0]=1
    eta[14,0],eta[11,1],eta[6,2],eta[9,3] = 1,1,-1/C,1/C
    eta[7,:] = sp.Matrix([[1/u,-A*v/u**2,0,0,0,v/u]])
    eta[13,:] = sp.Matrix([[-A*v/u**2,-1/u,0,0,v/u,0]])
    assert (zwords-eta*zwords[rows,:]).applyfunc(sp.factor).is_zero_matrix


if __name__ == "__main__":
    scalar_gates()
    binary()
    print("PASS: original odd volume, singular pure forms, unit pivots and both complete multiplication tables")
