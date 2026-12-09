"""Four explicit points certify both last resonant secant families at all closed parameters."""
from itertools import combinations
from random import Random
import sympy as S
from flint import nmod_mat

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import COEFFICIENTS,MIXED,X
from semisimple_fourth_root_two_planes_mixed_rank import mixed,z

r,h,t=S.symbols("r h t")
POINTS=tuple(S.eye(4)[:,j] for j in range(4))+(
    S.Matrix([1,1,1,1]),S.Matrix([-1,-1,1,1]),S.Matrix([-r,r,-1,1]),S.Matrix([r,-r,-1,1]))
FULL=(0,5,7,3)
TABLE={
 1:((FULL,(0,5,7),3,FULL),((0,5,7),(5,7),0,(3,5,7)),((5,7),(7,),5,(4,6)),
    ((7,),(),7,(6,)),((6,),(),6,(7,)),((4,6),(6,),4,(5,7)),((3,5,7),(5,7),3,(0,5,7))),
 -1:((FULL,(0,5,7),3,FULL),((0,5,7),(5,7),0,(3,4,6)),((5,7),(7,),5,(5,7)),
     ((7,),(),7,(7,)),((3,4,6),(4,6),3,(0,5,7)),((4,6),(6,),4,(4,6)),((6,),(),6,(6,))),
}


def source(sign):
    f,m,_=mixed(0,0)
    ratio=2*S.I/(t**2-2)
    vals={z:sign,**dict(zip([X[n] for n in (0,1,6,29,30,31)],(1,t,1,ratio,t*ratio,ratio)))}
    f=f.subs(vals)
    pure=(f[:4,:4].inv()*f[:4,4:]).applyfunc(S.cancel)
    k=h*(1-h**2)
    abeta=k*(1+r**2)/(1-r**2)
    ours=(1+h**2)*(1-r**2)/(2*k*r**2)
    diag=(-1/h,1,h,1)
    native=[]
    for i in range(4):
        q=S.zeros(4)
        q[i//2,i%2]=t*t-2
        q[2:,2:]=pure[i,:].reshape(2,2)*(t*t-2)
        native.append(q.applyfunc(S.cancel))
    m=m.subs(z,sign)
    for row in (0,3):
        q=S.zeros(4)
        for w,v in zip(MIXED,m[row,:]):
            q["abcd".index(w[0]),"abcd".index(w[1])]=v
        native.append(q)
    forms=[]
    for row in native:
        local={}
        for i in range(4):
            for j in range(4):
                v=row[i,j].subs({S.I:h**2,t:abeta})*diag[i]*diag[j]
                if i<2 and j<2:
                    v*=ours
                local[i,j]=S.cancel(v)
        den=S.lcm([v.as_numer_denom()[1] for v in local.values()])
        primitive=S.Poly(den,r).primitive()[1].as_expr()
        assert S.rem((r*(r**4-1))**8,primitive,r)==0
        forms.append(S.Matrix(4,4,lambda i,j:S.rem(S.cancel(local[i,j]*den).expand(),h**4+1,h)))
    return forms


def sing(v):
    return str(v).replace("**","^").replace(" ","")


def sample(v):
    return int(v.subs({r:263*pow(410,-1,1033)%1033,h:398}))%1033


def piv(rows):
    if not rows:
        return []
    matrix,n=nmod_mat(rows,1033).rref()
    return [next(j for j in range(matrix.ncols()) if matrix[k,j]) for k in range(n)]


def check(sign):
    forms=source(sign)
    cmd=["ring T=(0,h),(r),dp;minpoly=h^4+1;poly gate=r*(r^4-1);int ok=1;",
         "proc pick(matrix M,intvec rr,intvec cc){matrix B[size(rr)][size(cc)];int a,b;for(a=1;a<=size(rr);a++){for(b=1;b<=size(cc);b++){B[a,b]=M[rr[a],cc[b]];}}return(B);}"]
    rng=Random(32)
    def rank(tag,matrix,n,lower=True):
        if n==0:
            cmd.append("ideal Z"+tag+"="+",".join(sing(v) for v in matrix)+";")
            cmd.append(f'if(size(simplify(Z{tag},2))!=0){{ok=0;print("Z{tag}");}}')
            return
        cmd.append(f"matrix {tag}[{matrix.rows}][{matrix.cols}]="+",".join(sing(v) for v in matrix)+";")
        nums=[[sample(v) for v in row] for row in matrix.tolist()]
        rr=piv(list(zip(*nums)));cc=piv(nums)
        assert len(rr)==len(cc)==n,(tag,n,rr,cc)
        def det(rows,cols):
            return f"det(pick({tag},intvec("+",".join(str(x+1) for x in rows)+"),intvec("+",".join(str(x+1) for x in cols)+")))"
        if n<min(matrix.shape):
            terms=[det(rr+[j],cc+[k]) for j in range(matrix.rows) if j not in rr for k in range(matrix.cols) if k not in cc]
            cmd.append(f"ideal U{tag}="+",".join(terms)+";")
            cmd.append(f'if(size(simplify(U{tag},2))!=0){{ok=0;print("U{tag}");}}')
        if lower:
            cuts={(tuple(rr),tuple(cc))}
            for _ in range(12):
                rows=list(range(matrix.rows));cols=list(range(matrix.cols))
                rng.shuffle(rows);rng.shuffle(cols)
                b=[[nums[i][j] for j in cols] for i in rows]
                cuts.add((tuple(sorted(rows[k] for k in piv(list(zip(*b))))),
                          tuple(sorted(cols[k] for k in piv(b)))))
            cmd.append(f"ideal L{tag}="+",".join(det(a,b) for a,b in sorted(cuts))+";")
            cmd.append(f'if(reduce(gate^64,std(L{tag}))!=0){{ok=0;print("L{tag}");print(std(L{tag}));}}')
    def mult(space,rev=False):
        return S.Matrix(4*len(space),6,lambda i,j:((forms[j].T if rev else forms[j])*POINTS[space[i//4]])[i%4]).applyfunc(S.expand)
    table=TABLE[sign]
    ideals={(),*(m for m,_,_,_ in table)}
    for k,space in enumerate(sorted(ideals-{()})):
        rank("V"+str(k),S.Matrix.hstack(*(POINTS[v] for v in space)),len(space))
        rank("M"+str(k),mult(space),(0,3,5,6,6)[len(space)])
    for j in range(4,8):
        rank("N"+str(j),mult((j,),True),3)
        left=(j^1) if sign==1 else j
        rank("P"+str(j),S.Matrix([(POINTS[left].T*q*POINTS[j])[0].expand() for q in forms]),0)
    for j,k in combinations(range(4,8),2):
        rank(f"D{j}{k}",S.Matrix.hstack(POINTS[j],POINTS[k]),2)
    for k,(space,previous,j,colon) in enumerate(table):
        assert set(space)==set(previous)|{j} and len(space)==len(previous)+1
        assert previous in ideals and colon in ideals
        extra=S.Matrix([[(POINTS[v].T*q*POINTS[j])[0].expand() for q in forms] for v in colon])
        rank("A"+str(k),mult(previous).col_join(extra),(0,3,5,6,6)[len(previous)],False)
    cmd.append('if(ok){print("KOSZUL");}')
    singular_reduction(cmd,"KOSZUL")


def stabilizer(sign):
    _,_,fixed=mixed(0,0)
    ratio=2*S.I/(t*t-2)
    vals={z:sign,**dict(zip([X[j] for j in (0,1,6,29,30,31)],(1,t,1,ratio,t*ratio,ratio)))}
    w={word:S.cancel(value.subs(fixed).subs(vals)) for word,value in COEFFICIENTS.items()}
    for chars,mults in (("abcd",(1,1,-1,-1)),("badc",(1,S.I,S.I,1))):
        perm=dict(zip("abcd",chars));fac=dict(zip("abcd",mults))
        image={"".join(perm[j] for j in word):v*S.prod(fac[a] for a in word) for word,v in w.items()}
        assert all(S.cancel(image[word]-w[word])==0 for word in w)


if __name__=="__main__":
    for sign in (1,-1):
        check(sign)
        stabilizer(sign)
    print("PASS: both resonant fourth-root secant curves are regular for every B nonzero with B^2 != 2")
