"""Native diagonal-flag equations, two excluded tori and three regular PBW components."""
import sympy as S
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import H0,K,MIXED,PURE,X,both_pure
from verify_semisimple_fourth_root_two_planes_opposite_flag import sing
from verify_x_full22 import exact_hilbert_from_coefficients

F,M,_=both_pure(H0)
C=M[:4,4:]
I=S.I
VARIABLES=tuple(sorted(K.free_symbols,key=str))
BASE=["ring R=(0,i),("+",".join(map(str,VARIABLES))+"),dp;","minpoly=i^2+1;"]
COMMON="c28,c27,c19,c13,c12"
SETS={
    "P":"2*c28+i+1,4*c18-i+3,4*c14+3*i-1,2*c13+c27,2*c12+c19,8*c11-7*i-7,2*c27^2+(i+1)*c26,4*c19*c27+i,2*c19^2+(i+1)*c17",
    "Q":"2*c28-i-1,4*c18+i-3,4*c14-3*i+1,2*c13+c27,2*c12+c19,8*c11+7*i+7,2*c27^2-(i+1)*c26,4*c19*c27+i,2*c19^2-(i+1)*c17",
    "L":COMMON+",c26,c14+c18,c11+i*c18,c18^2+i",
    "T":COMMON+",c17,c26,c14*c18-i,c11*c14-c11*c18-2",
    "N":COMMON+",c17,c14+c18,c11+i*c18,c18^2+i",
    "D":"c27,c19,2*c18+i*c28,2*c14-i*c28,c13,c12,4*c11*c28+c28^2+4*i,4*c17*c26+c28^2-4*i",
}


def mutually_exhaustive():
    assert C.det()!=0
    schur=K*C.T.inv()*M[4:,4:]-C
    lines=BASE+["ideal E="+",".join(sing(p) for p in schur)+";","ideal G=std(E);"]
    for name,polys in SETS.items():
        lines.append(f"ideal {name}={polys};")
    lines+=["ideal J=intersect(P,Q);"]
    for name in ("L","T","N","D"):
        lines.append(f"J=intersect(J,{name});")
    lines+=["int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,G)!=0){ok=0;}}",
            'if(ok && '+' && '.join(f"size(reduce(E,std({name})))==0" for name in SETS)+'){print("EXHAUSTED");}']
    singular_reduction(lines,"EXHAUSTED")


def excluded_tori():
    for e in (1,-1):
        j=-I/4
        d={28:-e*(I+1)/2,18:e*(I-3)/4,14:e*(1-3*I)/4,13:-S.Rational(1,2),12:-j/2,
           11:7*e*(I+1)/8,27:1,19:j,26:-2*e/(I+1),17:-2*e*j**2/(I+1)}
        vals={X[k]:v for k,v in d.items()}
        field=S.QQ_I
        rel=[]
        for mat,words in ((F,PURE),(M.subs(vals),MIXED)):
            echelon,pivots=DomainMatrix.from_Matrix(mat.applyfunc(S.expand)).convert_to(field).rref()
            for row in echelon.to_list()[:len(pivots)]:
                rel.append([("abcd".index(w[0]),"abcd".index(w[1]),a) for w,a in zip(words,row) if a])
        assert exact_hilbert_from_coefficients(rel,field,4)[0]==[1,4,10,20,36]


def check_pbw(order,definitions):
    lines=BASE+definitions
    checks=[]
    for label,mat,words in (("F",F,PURE),("M",M,MIXED)):
        cols=sorted(range(8),key=lambda j:tuple(order.index(a) for a in words[j]),reverse=True)
        for d in range(1,9):
            sub=mat[:,cols[:d]]
            target=sum(order.index(words[j][0])>order.index(words[j][1]) for j in cols[:d])
            name=f"{label}a{d}"
            lines.append(f"matrix {name}[8][{d}]="+",".join(sing(v) for v in sub)+";")
            if target<d:
                checks.append(f"size(reduce(minor({name},{target+1}),G))==0")
            if target:
                lines.append(f"ideal {name}m=E,minor({name},{target});")
                checks.append(f"reduce(1,std({name}m))==0")
    lines.append('if('+' && '.join(checks)+'){print("PBW");}')
    singular_reduction(lines,"PBW")


def pbw_pivots():
    check_pbw("acbd",["ideal L="+SETS["L"]+";","ideal T="+SETS["T"]+";","ideal N="+SETS["N"]+";",
                "ideal E=intersect(intersect(L,T),N);","ideal G=std(E);"])


def main():
    mutually_exhaustive()
    excluded_tori()
    pbw_pivots()
    print("PASS: diagonal flag, all six closed components; two tori excluded, three PBW components fully classified")


if __name__=="__main__":
    main()
