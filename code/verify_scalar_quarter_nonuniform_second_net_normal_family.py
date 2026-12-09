"""All closed regular objects on the N2 square flag H=<a,b,c>."""
from functools import lru_cache
from itertools import product

import sympy as S
from sympy import I
from sympy.polys.matrices import DomainMatrix

from scalar_quarter_nonuniform_square_flag import Y,gauss_kernel,ring_input,singular_reduction


def source(eta):
    a,b,c,d=Y
    return gauss_kernel([a**2,a*b,a*c,b*c+eta*a*d,d*(b-c),d**2])


def alternatings(data,j):
    matrix=data["coefficient_matrix"]
    pf=data["pfaffian_function"]
    return [sum(((-1)**(j+k)*(1 if j<k else -1)*pf(tuple(x for x in range(6) if x not in (j,k)))
                 *matrix[k][l] for k in range(6) if j!=k),data["polynomial_ring"].zero)
            for l in range(6,12)]


def verify_necessity(data,eta):
    vs=data["symbols"]
    ring=data["polynomial_ring"]
    eqs=[ring_input(ring.from_expr(q)) for q in data["bordered_constraints"] if q!=0]
    eqs.append("sat*("+ring_input(ring.from_expr(data["SS_Pfaffian"]))+")-1")
    if eta:
        consequences = [p**2 for p in alternatings(data,0)]
    else:
        v=ring.gens
        consequences=[v[7],v[8],v[9],v[3]*(v[6]+v[10]),v[3]*v[2],v[3]*(2*v[4]+v[5]),
                      v[3]*(v[5]**2-2*(v[0]-v[1])*v[10])]
        zero = {vs[j]:0 for j in (3,7,8,9)}
        assert all(S.expand(p.as_expr().subs(zero))==0 for p in alternatings(data,5))
        sub = {vs[2]:0,vs[4]:-vs[5]/2,vs[6]:-vs[10],vs[7]:0,vs[8]:0,vs[9]:0}
        assert S.factor(data["SS_Pfaffian"].subs(sub)-(vs[0]+vs[1])*vs[10]*vs[11])==0
    commands=["ring R=0,("+",".join(map(str,vs))+",sat),dp;",
              "ideal Q="+",".join(eqs)+"; option(redSB); ideal G=slimgb(Q);",
              "ideal H="+",".join(ring_input(p) for p in consequences)+";",
              'if (size(reduce(H,G))==0){print("CONSEQUENCES");}']
    singular_reduction(commands,"CONSEQUENCES")


def check_presentation(data):
    vs=data["symbols"]
    u,v,s,h=S.symbols("u v s h",nonzero=True)
    values=(u+s**2/4,u-s**2/4,0,v,-s/2,s,-1,0,0,0,1,h)
    substitute=dict(zip(vs,values))
    assert S.factor(data["SS_Pfaffian"].subs(substitute)-2*u*h)==0
    assert all(S.factor(q.subs(substitute))==0 for q in data["bordered_constraints"])
    matrix=S.Matrix([[p.as_expr().subs(substitute) for p in row] for row in data["coefficient_matrix"]])
    rows=(matrix[:6,:]*data["frame"].T).applyfunc(S.factor)
    a,b,c,d=S.eye(4).columnspace()
    x,y=b-c,b+c-s*a
    mul=S.kronecker_product
    defining=[mul(a,x)-I*mul(x,a),mul(a,y)+I*mul(y,a),mul(d,x)+I*mul(x,d),
              mul(x,y)-mul(y,x)+4*I*u*mul(a,a),mul(a,d)-mul(d,a)+I*(mul(x,x)-mul(y,y))/(4*v),
              mul(d,d)-v/h*mul(a,a)]
    desired=S.Matrix.hstack(*defining).T

    def sym(rows):
        zero=S.zeros(rows.rows,1)
        return rows[:,[0,1,2,6,7,15]]+S.Matrix.hstack(zero,rows[:,4],rows[:,8],rows[:,9],rows[:,13],zero)
    assert S.factor(sym(desired).det())!=0
    difference=desired-sym(desired)*sym(rows).inv()*rows
    assert difference.applyfunc(S.factor)==S.zeros(6,16)
    L=S.Symbol("L")
    top=data["frame"]*matrix.subs({u:1,v:1,s:0,h:1/L})*data["frame"].T*L
    return L,top.applyfunc(S.expand)


def check_diamond(parameter,include_z):
    rules={"ax":{"xa":I},"ay":{"ya":-I},"dx":{"xd":-I},"yx":{"xy":1,"aa":4*I},
           "da":{"ad":1,"xx":I/4,"yy":-I/4},"dd":{"aa":parameter},"dy":{"yd":I}}
    if include_z:
        rules["dy"]["z"]=1
        rules.update({"zx":{"xz":-I},"zy":{"yz":-I},"za":{"az":I},"dz":{"zd":-I}})
    weights={"x":2,"y":2,"a":1,"d":4,"z":5}
    alphabet="xyazd"

    def order(word):
        return sum(weights[c] for c in word),tuple(alphabet.index(c) for c in word)
    assert all(order(before)>order(after) for before,row in rules.items() for after in row)

    @lru_cache(None)
    def normal(word):
        for n in range(len(word)-1):
            if word[n:n+2] in rules:
                return step(word,n)
        return {word:S.Integer(1)}

    def step(word,n):
        result={}
        for term,coef in rules[word[n:n+2]].items():
            for w,cc in normal(word[:n]+term+word[n+2:]).items():
                result[w]=result.get(w,0)+cc*coef
        return {w:S.expand(cf) for w,cf in result.items() if S.expand(cf)!=0}
    for u,v in product(rules,repeat=2):
        if u[-1]==v[0]:
            word=u+v[1]
            assert step(word,0)==step(word,1)


def laurent_rank(rows,variable):
    dm=DomainMatrix.from_Matrix(S.Matrix(rows)).convert_to(S.QQ_I.frac_field(variable))
    sparse=dm.to_sdm()
    rows=[dict(sparse.get(n,{})) for n in range(dm.shape[0])]
    n=0
    while n<len(rows):
        candidates=[(len(row),j,k) for j,row in enumerate(rows[n:],n) for k,c in row.items()
                    if len(c.numer)==len(c.denom)==1]
        if not candidates:
            break
        _,j,k=min(candidates)
        rows[n],rows[j]=rows[j],rows[n]
        pivot=rows[n][k]
        base={v:c/pivot for v,c in rows[n].items()}
        for j in range(n+1,len(rows)):
            mult=rows[j].get(k)
            if not mult:
                continue
            for v,p in base.items():
                val=rows[j].get(v,0)-mult*p
                if val:
                    rows[j][v]=val
                else:
                    rows[j].pop(v,None)
        n+=1
    assert not any(rows[n:])
    return n


def check_top(L,matrix):
    w={(a,b,c,d):matrix[4*a+b,4*c+d] for a,b,c,d in product(range(4),repeat=4)}
    assert all(S.expand(w[u[1:]+u[:1]]-I*w[u])==0 for u in w)
    assert laurent_rank([[w[(j,)+u] for j in range(4)] for u in product(range(4),repeat=3)],L)==4
    nums=list(product(range(4),repeat=2))
    rows=[[w[j,b,c,d] if h==a else 0 for h,j in nums]+[-w[a,b,c,j] if h==d else 0 for h,j in nums]
          for a,b,c,d in w]
    assert laurent_rank(rows,L)==31


if __name__=="__main__":
    data=source(0)
    verify_necessity(data,0)
    verify_necessity(source(1),1)
    L,top=check_presentation(data)
    check_diamond(L,True)
    check_diamond(L,False)
    check_top(L,top)
    print("PASS: all regular algebras in the second net, H=<a,b,c>, are the nonzero normal-quadric family")
