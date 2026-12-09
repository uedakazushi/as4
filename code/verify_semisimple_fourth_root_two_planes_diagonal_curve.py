"""Koszul filtration across the final diagonal-flag curve and all its special fibres."""
from functools import cache
from itertools import product

import sympy as S
from sympy.polys.matrices import DomainMatrix

from semisimple_fourth_root_two_planes import COEFFICIENTS,H0,MIXED,PURE,X,both_pure
from verify_semisimple_fourth_root_two_planes_diagonal_flag import SETS,check_pbw
from verify_x_full22 import exact_hilbert_from_coefficients

F,M,FIXED=both_pure(H0)
t=S.Symbol("t")
I=S.I
FIELD=S.QQ_I.frac_field(t)
ALPHABET="abcd"
DIMS=(1,4,6,4,1)

# Each row gives the plane's generators, the preceding plane, the added generator,
# and the colon plane. The labels 0 through 9 index POINTS.
TABLE=(
    ((0,4,7,1),(0,4,7),1,(0,4,7,1)),((0,4,7),(4,7),0,(0,5,8)),
    ((4,7),(4,),7,(3,9)),((4,),(),4,(6,)),((6,),(),6,(2,)),((2,),(),2,(9,)),
    ((9,),(),9,(5,)),((5,),(),5,(7,)),((7,),(),7,(3,)),((3,),(),3,(8,)),((8,),(),8,(4,)),
    ((3,9),(9,),3,(3,8)),((3,8),(8,),3,(2,8)),((2,8),(2,),8,(4,7)),
    ((0,5,8),(5,8),0,(0,2,8)),((5,8),(5,),8,(4,9)),((4,9),(4,),9,(5,8)),
    ((0,2,8),(2,8),0,(0,3,6)),((0,3,6),(3,6),0,(0,5,6)),((3,6),(6,),3,(4,8)),
    ((4,8),(4,),8,(4,8)),((0,5,6),(5,6),0,(0,4,9)),((5,6),(5,),6,(2,8)),
    ((0,4,9),(4,9),0,(0,3,9)),((0,3,9),(3,9),0,(0,2,7)),((0,2,7),(2,7),0,(0,4,7)),
    ((2,7),(2,),7,(3,6)),
)


def first_point(e):
    return (e,I/e,0,1)


def next_point(e):
    return (2*I*e,2*I/e,-2*e**2,t)


POINTS=((0,1,0,0),(0,0,0,1),*(next_point(e) for e in (I,-I,-1,1)),
        *(first_point(e) for e in (-1,1,-I,I)))


def coefficients(t,x,y):
    vals={j:0 for j in (11,12,13,14,17,18,19,26,27,28)}
    vals.update({11:-t/4-I/t,14:I*t/2,17:x,18:-I*t/2,26:y,28:t})
    return {**FIXED,**{X[j]:v for j,v in vals.items()}}


def scaled_tensor():
    vals=coefficients(t,1,I-t**2/4)
    weights=dict(zip(ALPHABET,(1,-1,2,0)))
    w={}
    for word,expr in COEFFICIENTS.items():
        value=expr.subs(vals)
        if value!=0:
            exponent=sum(weights[a] for a in word)-2
            assert exponent%4==0
            w[word]=S.expand(value*t**(exponent//4))
    return w


W=scaled_tensor()


@cache
def matrix(space,d):
    if not space:
        return S.zeros(0,4**(4-d))
    tails=["".join(p) for p in product(ALPHABET,repeat=4-d)]
    return S.Matrix([
        [S.expand(sum(v*W.get("".join(pref)+ch+s,0)
                      for ch,v in zip(ALPHABET,POINTS[j]) if v)) for s in tails]
        for j in space for pref in product(ALPHABET,repeat=d-1)
    ])


def domain_matrix(m,field):
    return DomainMatrix.from_Matrix(m).convert_to(field)


@cache
def rank(space,d,val):
    src=matrix(space,d)
    if val is not None:
        return domain_matrix(src.subs(t,val).applyfunc(S.expand),S.QQ_I).rank()
    n=domain_matrix(src,FIELD).rank()
    if n:
        gcd=S.Integer(0)
        for sample in (1,-1,2,-2,3,I,-I,3*I,5,-7):
            mat=domain_matrix(src.subs(t,sample).applyfunc(S.expand),S.QQ_I)
            cols=mat.rref()[1]
            if len(cols)!=n:
                continue
            rows=mat.transpose().rref()[1]
            delta=src.extract(rows,cols).det(method="domain-ge")
            gcd=S.gcd(gcd,S.expand(delta),extension=I)
            if gcd==1:
                break
        assert gcd!=0
        allowed={t,t-1-I,t+1+I,t-2*I,t+2*I}
        assert all(p in allowed for p,_ in S.factor_list(gcd,extension=I)[1])
    return n


def filtration(val=None):
    ideals={(),*(m for m,_,_,_ in TABLE)}
    field=FIELD if val is None else S.QQ_I
    for space,previous,k,colon in TABLE:
        assert previous in ideals and colon in ideals
        assert set(space)==set(previous)|{k} and len(space)==len(previous)+1
        lhs=S.Matrix([
            [S.expand(sum(a*b*W.get(i+j+p+q,0)
                          for i,a in zip(ALPHABET,POINTS[v]) if a
                          for j,b in zip(ALPHABET,POINTS[k]) if b)) for p,q in product(ALPHABET,repeat=2)]
            for v in colon
        ])
        augmented=matrix(previous,2).col_join(lhs)
        if val is not None:
            augmented=augmented.subs(t,val).applyfunc(S.expand)
        assert domain_matrix(augmented,field).rank()==rank(previous,2,val)
        quotient=[rank(space,d,val)-rank(previous,d,val) for d in range(1,5)]
        kernel=[a-b for a,b in zip(DIMS,quotient+[0])]
        assert kernel==[0]+[rank(colon,d,val) for d in range(1,5)]
    assert tuple(rank(TABLE[0][0],d,val) for d in range(1,5))==DIMS[1:]


def excluded():
    for val in (1+I,-1-I):
        sub=coefficients(val,1,I-val**2/4)
        rel=[]
        for mat,words in ((F,PURE),(M.subs(sub),MIXED)):
            echelon,pivots=domain_matrix(mat.applyfunc(S.expand),S.QQ_I).rref()
            for row in echelon.to_list()[:len(pivots)]:
                rel.append([(ALPHABET.index(w[0]),ALPHABET.index(w[1]),a) for w,a in zip(words,row) if a])
        assert exact_hilbert_from_coefficients(rel,S.QQ_I,4)[0]==[1,4,10,20,36]


def swap():
    tt,x,y=S.symbols("T x y",real=True)
    vals=coefficients(tt,x,y)
    swap_vals=coefficients(I*tt,I*y,I*x)
    perm=str.maketrans("abcd","cdab")
    for word,src in COEFFICIENTS.items():
        partner=word.translate(perm)
        expected=I**sum(ch in "cd" for ch in word)*S.conjugate(COEFFICIENTS[partner].subs(vals))
        assert S.simplify(expected-src.subs(swap_vals))==0


def central_fibres():
    # Here x=y=0 and t^2=4i. Exact inversion pivots for a<d<c<b.
    check_pbw("adcb",["ideal E="+SETS["D"]+",c17,c26;ideal G=std(E);"])


if __name__=="__main__":
    excluded()
    swap()
    central_fibres()
    for h in (None,2*I,-2*I):
        filtration(h)
    print("PASS: complete final diagonal curve, all t nonzero except t^2=2i are AS regular")
