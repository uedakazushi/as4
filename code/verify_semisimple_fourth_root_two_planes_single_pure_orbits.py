"""Explicit coefficient components on the one-pure invertible binary form charts."""
import sympy as S
from scalar_quarter_nonuniform_square_flag import singular_reduction
from semisimple_fourth_root_two_planes import K
from verify_semisimple_fourth_root_two_planes_opposite_flag import sing
from verify_semisimple_fourth_root_two_planes_single_pure import source


def equations(free,*eq):
    return [str(q) for q in sorted(K.free_symbols,key=str) if int(str(q)[1:]) not in free]+list(eq)


def check(q,ideals,gates=(),fixed=(),params=()):
    _,m,_=source(q)
    c=m[:4,4:]
    degrees=K*c.T.adjugate()*m[4:,4:]-c*c.det()
    names=[*sorted(K.free_symbols,key=str),*params]
    cmd=["ring R=(0,i),("+",".join(map(str,names))+"),dp;minpoly=i^2+1;",
         "ideal E="+",".join([*(sing(x) for x in degrees),*gates,*fixed])+";ideal V=std(E);"]
    for n,part in enumerate(ideals):
        cmd.append(f"ideal X{n}="+",".join([*part,*gates,*fixed])+";")
    cmd.append("ideal J=X0;")
    for n in range(1,len(ideals)):
        cmd.append(f"J=intersect(J,X{n});")
    cmd+=["int n;int ok=1;for(n=1;n<=size(J);n++){if(reduce(J[n]^4,V)!=0){ok=0;}}",
          'if(ok && '+' && '.join(f"size(reduce(E,std(X{n})))==0" for n in range(len(ideals)))+'){print("EXHAUSTED");}']
    singular_reduction(cmd,"EXHAUSTED")


def quantum(v):
    vs=sing(v)
    gh=f"c14*c18-({vs})"
    ideals=[equations({14,18},gh)]
    for free,extra in ((11,"c18^2-i"),(17,"c18^2+i"),
                       (26,f"c18^2-i*({vs})^2"),(28,f"c18^2+i*({vs})^2")):
        ideals.append(equations({14,18,free},gh,extra))
    if v==S.I:
        ideals.append(equations({11,17,26,28},"c11*c28+i","c17*c26-i"))
        check([0,1,-v,0],ideals)
    else:
        check([0,1,-v,0],ideals,gates=("iv*v*(v^4-1)-1",),params=(v,"iv"))


def symmetric():
    high=["c14+c18","2*c18^2-1","2*c11*c28-1","c27^2+c26*c28","c19^2-c17*c28",
          "c19*c27+i*c18*c28","2*c12*c27+1","2*c13*c19+1"]
    check([0,1,1,0],[
        equations({14,18},"c14*c18+1"),equations({13,19},"c13*c19+1"),
        equations({14,18,11,26},"c14-i*c18","c18^2-i"),
        equations({14,18,17,28},"c14+i*c18","c18^2+i"),high])


def alternating():
    _,m,_=source([0,1,-1,0])
    c=m[:4,4:]
    matrix=K*c.T.inv()*m[4:,4:]-c
    names=sorted(K.free_symbols,key=str)
    args=["ring R=(0,i),("+",".join(map(str,names))+"),dp;minpoly=i^2+1;",
          "ideal E="+",".join(sing(x) for x in matrix)+";ideal V=std(E);",
          'if(reduce((c11*c17-c12^2)^2,V)==0 && reduce((c26*c28-c27^2)^2,V)==0){print("BLOCKS");}']
    singular_reduction(args,"BLOCKS")
    for free,fixed in (
        ({11,13,14,18,26},("c11-1","c12","c17")),
        ({13,14,18,26},("c11","c12","c17","c26-1","c27","c28")),
    ):
        check([0,1,-1,0],[equations(free,"c14+i*c18","c18^2-i")],fixed=fixed)
    check([0,1,-1,0],[equations({13,14,18,19},"c14*c18-c13*c19-1")],
          fixed=("c11","c12","c17","c26","c27","c28"))


def jordan():
    check([1,1,-1,0],
          [equations({13,14,18},"c14+c18","c18^2+1")])


if __name__=="__main__":
    quantum(S.Symbol("v"))
    quantum(S.I)
    symmetric()
    alternating()
    jordan()
    print("PASS: all quantum, alternating, symmetric and Jordan single-pure coefficient components")
