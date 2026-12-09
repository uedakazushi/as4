"""Test every critical balanced surface fiber, also on the line at infinity."""
from itertools import product

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_four_both_balanced_surface import A,I,T,coefficients
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import determinant

v = sp.Symbol("v")
variables = (v,A,T)
field = GaussianMultivariateFunctionField(*variables)
fractions = sp.QQ_I.frac_field(*variables)
point_minors = "012,012 012,013 012,014 012,024"


def columns(sign,alpha,offset,infinity):
    return table(coefficients(I,sign,v**2,alpha,offset,infinity),field)


def vector(*values):
    return [field.from_sympy(sp.sympify(w)) for w in values]


def witnesses(sign,infinity):
    indices = ["123,015 123,012"]*2+["023,235 023,012 023,013"]*2+[point_minors]*4
    if infinity:
        indices[2 if sign<0 else 3] = "023,235 023,012"
        for j in ([5,7] if sign<0 else [4,6]):
            indices[j] = "012,012 012,014 012,024"
    if sign==1:
        indices.append("12346,01234 12346,01245")
        indices.append("01234,01245" if infinity else "01234,01245 01234,01234 01345,01234 01345,01245")
    else:
        indices.append("12347,01245" if infinity else "12347,01234 12347,01245")
        indices.append("01234,01245" if infinity else "01234,01245 01245,01245")
    return indices+["02345,01234","01267,01234"]


def cas_polynomial(expr):
    terms = []
    for powers,c in sp.Poly(expr,*variables,domain=sp.QQ_I).terms():
        factors = ["("+encode(c).replace("I","jj")+")"]
        factors.extend(f"{name}^{power}" for name,power in zip(variables,powers) if power)
        terms.append("*".join(factors))
    return "+".join(terms) or "0"


def verify_ranks(matrices,indices,units):
    src = 'ring S=(0,jj),(v,A,T),dp;minpoly=jj^2+1;LIB "elim.lib";option(redSB);\n'
    src += "ideal U="+",".join(cas_polynomial(w) for w in units)+";\n"
    src += '''proc stripUnits(poly h,ideal U){
        if(h==0){return(0);} int j;
        for(j=1;j<=size(U);j++){while(reduce(h,std(ideal(U[j])))==0){h=h/U[j];}}
        return(h);
    }
    int j;ideal J;ideal G;poly h;
'''
    for j,(mat,chosen) in enumerate(zip(matrices,indices)):
        assert rank(mat,field)==(3 if j<8 else 5)
        src += 'J=0;\n'
        for entry in chosen.split():
            rows,cols = entry.split(",")
            w = determinant([[mat[int(i)][int(k)] for k in cols] for i in rows],field)
            assert w
            frac = field.to_fraction_field(fractions,w)
            src += f'if(deg(stripUnits({cas_polynomial(frac.denom.as_expr())},U))>0){{ERROR("denominator");}}\n'
            src += 'h=stripUnits('+cas_polynomial(frac.numer.as_expr())+',U);J=J,h;\n'
        src += '''G=std(J);
        for(j=1;j<=size(U);j++){if(G[1]!=1){G=std(sat(G,ideal(U[j]))[1]);}}
        if(G[1]!=1){ERROR("rank drop outside the claimed boundary");}
'''
    run_singular(src,"VERIFIED CRITICAL RANKS")


def positive(sign,infinity):
    C = columns(sign,A,T,infinity)
    X,Y,P,Q = [vector(*(1 if j==n else 0 for j in range(4))) for n in range(4)]
    z,partner = vector(0,0,v,1),vector(0,0,-v,1)
    h = v**2-1
    if sign==1:
        w1,w2 = vector(1-I,0,0,h),vector(1-I,1-I,h,0)
    else:
        w1,w2 = vector(I-1,0,h,0),vector(1-I,v**2*(1-I),v*h,0)
    planes = [(X,Y),(P,Q),(Y,w1),(z,w2)]
    mats = []
    for pt,other in [(X,X),(Y,Y),(z,partner),(partner,z)]:
        left = product_rows(C,pt)
        assert all(not dot(other,col) for col in zip(*left))
        mats.extend([left,product_rows(C,pt,False)])
    for first,last in planes:
        mats.append(product_rows(C,first)+product_rows(C,last))
    for src,extra,plane in [(X,Y,planes[2]),(Y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(C,extra)
        assert rank(product_rows(C,src)+[[dot(w,col) for col in zip(*rows)] for w in plane],field)==3
    mixed = v**2
    if infinity:
        first,last = [T*mixed,-T,-I,I],[1,-I*mixed,-1,I]
        dets = [I*T*h,-I*h]
    else:
        w = 1+A*A*T
        b = mixed*w+A*T
        c = w+A*T
        first = [(A*mixed+1)*w,-(A+1)*w,-I*b,I*c]
        last = [b,-I*T*(A*mixed+1),-c,I*T*(A+1)]
        dets = [-I*h*w,I*h*T]
    if sign<0:
        first,last = [last[j] for j in (0,2,1,3)],[first[j] for j in (0,2,1,3)]
        dets.reverse()
    for j,(block,ids) in enumerate(zip((first,last),[(8,9,12,13),(2,3,6,7)])):
        assert sp.expand(block[0]*block[3]-block[1]*block[2]-dets[j])==0
        ker, = nullspace(mats[8+j],field)
        actual = [dot(row,ker) for row in C]
        target = [field.zero]*16
        for ix,w in zip(ids,vector(*block)):
            target[ix] = w
        assert actual[ids[0]] and all(w*target[ids[0]]==b*actual[ids[0]] for w,b in zip(actual,target))
    units = [v,v-1,v+1,v-I,v+I,T]
    if not infinity:
        units += [1+A,1+A*v**2,1+A**2*T,A*v-I,A*v+I]
    verify_ranks(mats,witnesses(sign,infinity),units)


def boundaries(sign):
    for alpha,offset,infinity in [(A,0,False),(A,-1/A**2,False),(0,0,True)]:
        C = columns(sign,alpha,offset,infinity)
        rels = [[(j//4,j%4,C[j][i]) for j in range(16) if C[j][i]] for i in range(6)]
        assert hilbert(rels,field,4)[0]==[1,4,10,20,37]
    x,y,z,zp = vector(1,0,0,0),vector(0,1,0,0),vector(0,0,v,1),vector(0,0,-v,1)
    for j,(alpha,pt,partner) in enumerate([(-1,y,y),(-1/v**2,x,x),(I/v,z,zp),(-I/v,zp,z)]):
        C = columns(sign,alpha,T,False)
        outgoing = nullspace(list(map(list,zip(*product_rows(C,pt)))),field)
        incoming = nullspace(list(map(list,zip(*product_rows(C,pt,False)))),field)
        assert len(outgoing)==len(incoming)==2
        rows = [[dot(last,col) for col in zip(*product_rows(C,first))] for first,last in product(outgoing,incoming)]
        blocks = nullspace(list(map(list,zip(*rows))),field)
        if j<2:
            assert len(blocks)==2
        else:
            block, = blocks
            assert block[0]*block[3]-block[1]*block[2]
            for first,last in [(pt,partner),(partner,pt)]:
                assert all(not dot(last,col) for col in zip(*product_rows(C,first)))


if __name__=="__main__":
    for sign in (1,-1):
        for infinity in (False,True):
            positive(sign,infinity)
        boundaries(sign)
    print("PASS: full regularity, excluded curves and infinity fibers on both critical balanced surfaces")
