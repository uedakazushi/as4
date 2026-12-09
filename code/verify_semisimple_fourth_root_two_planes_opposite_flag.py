"""The opposite-pivot chart with two nonzero pure layers, full AS and automorphisms."""
from functools import cache
from itertools import product
import sympy as S
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import COEFFICIENTS,H1,K,MIXED,PURE,X,both_pure
from verify_x_full22 import exact_hilbert_from_coefficients

F,M,FIXED=both_pure(H1)
z=S.Symbol("z")
TABLE=((2,0,1,2),(3,2,0,10),(7,3,2,13),(8,0,3,8),(10,8,1,3),(11,10,0,14),
       (12,8,2,10),(13,12,0,7),(14,12,1,11),(15,14,0,15))


def sing(x):
    return str(S.expand(x)).replace("**","^").replace("I","i").replace(" ","")


def components():
    lines=["ring R=(0,i),("+",".join(map(str,sorted(K.free_symbols,key=str)))+"),dp;","minpoly=i^2+1;",
           "matrix M[8][8]="+",".join(sing(x) for x in M)+";ideal I=minor(M,5);ideal GB=std(I);",
           "ideal A=c28,c27,c26,c19,c18,c17,c14;",
           "ideal D=c28,c19-i*c27,c18,c17-c26,c14,c12-i*c13,c11;"]
    for s,name in ((1,"P"),(-1,"Q")):
        T=K.copy()
        T[0,1]=T[1,0]=T[0,1]-s
        T[0,2]=T[2,0]=T[0,2]+s*S.I
        lines.extend([f"matrix {name}m[4][4]="+",".join(sing(x) for x in T)+";",
                      f"ideal {name}=minor({name}m,2),c14-c18;"])
    lines+=["ideal J=intersect(A,D);J=intersect(J,P);J=intersect(J,Q);",
            "int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,GB)!=0){ok=0;}}",
            'if(ok && size(reduce(I,std(A)))==0 && size(reduce(I,std(D)))==0 && '
            'size(reduce(I,std(P)))==0 && size(reduce(I,std(Q)))==0){print("EXHAUSTED");}']
    singular_reduction(lines,"EXHAUSTED")


def excluded_components():
    x,y,v=S.symbols("x y v")
    field=S.QQ_I.frac_field(x,y,v)
    for sign in (0,1,-1):
        if sign:
            t=[1,x,y,x*y]
            n=v*S.Matrix(t)*S.Matrix(t).T
            n[0,1]=n[1,0]=n[0,1]+sign
            n[0,2]=n[2,0]=n[0,2]-sign*S.I
            sub={K[a,b]:n[a,b] for a,b in product(range(4),repeat=2)}
        else:
            sub={X[11]:x,X[12]:y,X[13]:v}
            t=[1,0,0,0]
        sub.update({p:0 for p in M.free_symbols-set(sub)})
        m=M.subs(sub).applyfunc(S.expand)
        augmented=m.col_join(S.Matrix([t+[0]*4,[0]*4+t]))
        assert DomainMatrix.from_Matrix(m).convert_to(field).rank()==4
        assert DomainMatrix.from_Matrix(augmented).convert_to(field).rank()==4


def linear_component(x,y,z):
    vals={j:0 for j in (11,14,18,28)}
    vals.update({12:S.I*z,13:z,17:x,19:S.I*y,26:x,27:y})
    return {X[j]:v for j,v in vals.items()}


def shear():
    x,y,z,h=S.symbols("x y z h")
    T=S.Matrix([[1,S.I*h,h,S.I*h*h],[0,1,0,h],[0,0,1,S.I*h],[0,0,0,1]])
    lhs=T*K.subs(linear_component(x,y,z))*T.T
    rhs=K.subs(linear_component(x+2*S.I*h*y,y,z+h*x+S.I*h*h*y))
    assert (lhs-rhs).applyfunc(S.expand)==S.zeros(4)


def excluded_point():
    field=S.QQ_I
    rows=[]
    for block,words in [(F,PURE),(M.subs(linear_component(1,0,0)),MIXED)]:
        dm=DomainMatrix.from_Matrix(block).convert_to(field)
        echelon,pivots=dm.rref()
        for row in echelon.to_list()[:len(pivots)]:
            rows.append([("abcd".index(w[0]),"abcd".index(w[1]),v) for w,v in zip(words,row) if v])
    assert exact_hilbert_from_coefficients(rows,field,4)[0]==[1,4,10,20,38]


def uniform_filtration():
    field=S.QQ_I.frac_field(z)
    values={**FIXED,**linear_component(0,1,z)}
    w={word:v.subs(values).expand() for word,v in COEFFICIENTS.items()}
    dims=(1,4,6,4,1)

    @cache
    def rank(mask,degree,extra=()):
        starts=["".join(pref)+ch for pref in product("abcd",repeat=degree-1)
                for j,ch in enumerate("abcd") if mask>>j&1]+list(extra)
        tails=["".join(t) for t in product("abcd",repeat=4-degree)]
        if not starts:
            return 0
        src=S.Matrix([[w.get(s+t,0) for t in tails] for s in starts])
        size=DomainMatrix.from_Matrix(src).convert_to(field).rank()
        if not size:
            return 0
        gcd=S.Integer(0)
        for val in (0,1,2,3,-1,S.I,2*S.I):
            sample=DomainMatrix.from_Matrix(src.subs(z,val).applyfunc(S.expand)).convert_to(S.QQ_I)
            cols=sample.rref()[1]
            if len(cols)<size:
                continue
            rows=sample.transpose().rref()[1]
            minor=src.extract(rows,cols).det()
            gcd=S.gcd(gcd,S.expand(minor),extension=S.I)
            if not gcd.has(z):
                break
        assert not gcd.has(z),(mask,degree,extra,gcd)
        return size

    def sizes(mask):
        return [0]+[rank(mask,d) for d in range(1,5)]

    ideals={0,*(m for m,p,j,c in TABLE)}
    assert sizes(15)==[0,4,6,4,1]
    for m,previous,j,colon in TABLE:
        assert previous in ideals and colon in ideals
        assert m==previous+(1<<j) and not previous>>j&1
        products=tuple(letter+"abcd"[j] for k,letter in enumerate("abcd") if colon>>k&1)
        assert rank(previous,2,products)==rank(previous,2)
        quotient=[a-b for a,b in zip(sizes(m),sizes(previous))]
        assert [n-y for n,y in zip(dims,quotient[1:]+[0])]==sizes(colon)


if __name__=="__main__":
    components()
    excluded_components()
    excluded_point()
    shear()
    uniform_filtration()
    print("PASS: opposite mixed pivot, two nonzero pure quartics: exactly A^1 regular classes")
