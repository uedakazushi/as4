"""Classification on the critical surface where the eigenvalue and internal ratios square to -1."""
from itertools import combinations

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_zero_rank_five_complement_rank_one import a,b,c,d,g,i,l,m,p,native_tensor,beta,gamma
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import coefficients,off,primitive_residual,support
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,matrix_code,minor,run_singular
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange

I = sp.I
A = (1+I)/2
coordinates = (g,i,l,m,p)
s = sp.Symbol("s")
linear = {d:-I*i+m-I*p-I, c:-i+l-2*I*m-p+I-1,
          b:-I*g-2*I*i+m-I*p-2*I, a:-g-4*i+l-4*I*m-3*p-4}
quadrics = [
    m**2-l*p-(I+1)*m+I,
    i*m+I*i*p-m*p+I*p**2-I*i+(I+1)*m+I*p-I+1,
    g*m+I*g*p+2*I*i*p-m*p+I*p**2-I*g+I*p,
    i*l+i*p-l*p+2*I*m*p+p**2-(I+1)*i+(I+1)*l+(1-I)*m+(1-I)*p-I-1,
    g*l+g*p+4*i*p-l*p+4*I*m*p+3*p**2-(I+1)*g-(2*I+2)*i+(2-2*I)*m+(3-I)*p-2*I-2,
    2*i**2-2*g*p+(I+1)*g+(2*I+2)*i+(I+1)*p,
]
parabola = (s-1)*(s-I)/A
curves = [
    (A,-A,-s-2*A,I*(s+1),s), (s,-A,A,A,A),
    (A,-A,parabola,s,A), (4*I*s+parabola-4*I,-2*I*s-parabola+I-1,A,s,parabola),
]


def ideal(expressions):
    return "ideal("+",".join(encode(sp.expand(e)).replace("I","j0") for e in expressions)+")"


def ring(variables):
    names = ",".join(map(str,variables))
    return f'ring S=(0,j0),({names}),dp;minpoly=j0^2+1;option(redSB);LIB "primdec.lib";\n'


def verify_surface():
    residual = primitive_residual(I)
    src = ring(coefficients)
    src += "ideal J=std("+ideal(residual)+");\n"
    src += "ideal H=std("+ideal([key-expr for key,expr in linear.items()]+quadrics)+");\n"
    src += '''if(size(reduce(J,H)) || size(reduce(H,J)) || dim(H)!=2){ERROR("surface equations");}
'''
    run_singular(src,"VERIFIED ORIGINAL SURFACE")


def tensor():
    vals = {**support(I,I),**{key:I*linear.get(key,key) for key in coefficients}}
    return native_tensor(off,vals[beta],vals[gamma],I,vals).applyfunc(sp.expand)


def verify_filtration(columns):
    src = ring(coordinates)+"ideal H=std("+ideal(quadrics)+");\n"
    # Each curve has a coordinate equal to its parameter. Its graph ideal
    # remains valid over every algebraically closed extension of Q(I).
    for j,curve in enumerate(curves):
        ind = curve.index(s)
        equations = [key-expr.subs(s,coordinates[ind]) for key,expr in zip(coordinates,curve)]
        src += f"ideal B{j}=std("+ideal(equations)+");\n"
        src += f'if(size(reduce(H,B{j}))){{ERROR("curve outside surface");}}\n'
    src += "ideal boundary=intersect(B0,B1,B2,B3);\n"
    fixed = [(s,-s,sp.S.Zero,I,s),(sp.S.Zero,-2*A,s,sp.S.One,sp.S.Zero)]
    src += "ideal stabilizer=std(H+"+ideal([g-p,l-linear[a],m+linear[b]])+");\n"
    for j,curve in enumerate(fixed):
        ind = curve.index(s)
        equations = [key-sp.sympify(expr).subs(s,coordinates[ind]) for key,expr in zip(coordinates,curve)]
        src += f"ideal F{j}=std("+ideal(equations)+");\n"
        src += f"ideal cut{j}=std(radical(F{j}+boundary));\n"
        src += f"ideal pt{j}=std(F{j}+"+ideal([coordinates[ind]-A])+");\n"
        src += f'if(size(reduce(cut{j},pt{j})) || size(reduce(pt{j},cut{j}))){{ERROR("fixed boundary");}}\n'
    src += 'ideal fixed=std(intersect(F0,F1));ideal T=std(radical(stabilizer));\n'
    src += 'if(size(reduce(T,fixed)) || size(reduce(fixed,T))){ERROR("fixed lines");}kill T;\n'
    src += '''proc checkLower(ideal J){
        ideal T=std(radical(H+J));
        if(size(reduce(boundary,T))){ERROR("uncovered rank drop");}
    }
'''
    def matrix(name,mat):
        return matrix_code(name,mat.applyfunc(sp.expand)).replace("I","j0")
    def left(pt):
        return sp.kronecker_product(pt.T,sp.eye(4))*columns
    def right(pt):
        return sp.kronecker_product(sp.eye(4),pt.T)*columns
    x,y,P,Q = [sp.eye(4)[:,j] for j in range(4)]
    z,other = Q+I*P,Q-I*P
    w1,w2 = (1-I)*x/2+P,A*(x-y)+P
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    src += matrix("C",columns)
    for pt,partner in [(x,x),(y,y),(z,other),(other,z)]:
        assert (partner.T*left(pt)).applyfunc(sp.expand).is_zero_matrix
        for mat in (left(pt),right(pt)):
            src += matrix("M",mat)
            src += 'if(size(reduce(minor(M,4,H),H))){ERROR("point upper rank");}\n'
            src += 'checkLower(minor(M,3,H));kill M;\n'
    for ind,(v,w) in enumerate(planes):
        mat = left(v).col_join(left(w))
        src += matrix("M",mat)
        src += 'if(size(reduce(minor(M,6,H),H))){ERROR("plane upper rank");}\n'
        src += 'checkLower(minor(M,5,H));\n'
        if ind<2:
            block = [(8,9,12,13),(2,3,6,7)][ind]
            src += 'ideal D=0;matrix v[6][1];matrix col;\n'
            for rows in combinations(range(8),5):
                if any(mat[row,:].is_zero_matrix for row in rows):
                    continue
                for h in range(6):
                    cols = [j for j in range(6) if j!=h]
                    src += f'v[{h+1},1]=(-1)^{h}*reduce({minor(rows,cols)},H);\n'
                src += 'col=reduce(C*v,H);\n'
                outside = ",".join(f"col[{j+1},1]" for j in range(16) if j not in block)
                src += f'if(size(ideal({outside}))){{ERROR("wrong support");}}\n'
                j,k,n,h = [idx+1 for idx in block]
                src += f'D=D,reduce(col[{j},1]*col[{h},1]-col[{k},1]*col[{n},1],H);\n'
            src += 'checkLower(D);kill D,v,col;\n'
        src += 'kill M;\n'
    for v,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        mat = sp.Matrix.vstack(left(v),*(pt.T*left(extra) for pt in plane))
        src += matrix("M",mat)+'if(size(reduce(minor(M,4,H),H))){ERROR("colon");}kill M;\n'
    run_singular(src,"VERIFIED CRITICAL FILTRATION")


def verify_boundary(columns):
    field = GaussianMultivariateFunctionField(s)
    for j,curve in enumerate(curves):
        sub = dict(zip(coordinates,curve))
        mat = columns.subs(sub,simultaneous=True).applyfunc(sp.expand)
        table = [[field.from_sympy(w) for w in row] for row in mat.tolist()]
        relations = [[(k//4,k%4,table[k][h]) for k in range(16) if table[k][h]] for h in range(6)]
        expected = [1,4,10,20,35,63] if j<2 else [1,4,10,20,37]
        assert hilbert(relations,field,len(expected)-1)[0]==expected


def verify():
    verify_surface()
    W = tensor()
    row = dict(zip(coordinates,(p,i,linear[a],-linear[b],g)))
    diff = exchange(W,[1,0,2,3],[-1,-1,-1,1],-1)-W.subs(row,simultaneous=True)
    differences = {sp.expand(w) for w in diff}-{0}
    if differences:
        src = ring(coordinates)+"ideal H=std("+ideal(quadrics)+");\n"
        src += "if(size(reduce("+ideal(differences)+',H))){ERROR("row exchange");}\n'
        run_singular(src,"VERIFIED ROW EXCHANGE")
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    columns = sp.Matrix.hstack(*[(W[:,4*j+h]+W[:,4*h+j])/2 for j,h in pairs])
    verify_filtration(columns)
    verify_boundary(columns)


if __name__=="__main__":
    verify()
    print("PASS: every critical-surface fiber, boundary, and graded isomorphism")
