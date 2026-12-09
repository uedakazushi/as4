"""The whole wzw=0 phase stratum on the marked B2s zw chart fails degree six."""
from functools import lru_cache
from itertools import combinations, product
from math import lcm
import os
from pathlib import Path
import shutil
import subprocess

import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from scalar_quarter_two_point_b2s_word_model import A, B, phases, word_model


i = sp.I
h,l,n = sp.symbols("h l n")
hwords = tuple("".join(v) for v in product("xyz",repeat=2))
wwords = ("wx","wy","wz","xw","yw","zw")
v = phases


def fmt(f, variables):
    polynomial = sp.Poly(f,*variables,extension=i)
    den = lcm(*(int(a.q) for _,c in polynomial.terms() for a in c.as_real_imag()))
    return sp.sstr(sp.expand(den*f)).replace("**","^").replace("I","ii")


def memberships(variables, equations, gate, targets, units=()):
    variables = [*variables,h]
    text = lambda f: fmt(f,variables)
    source = ",".join(dict.fromkeys(text(f) for f in equations if f))
    script = "ring k=(0,ii),("+",".join(map(str,variables))+"),dp; minpoly=ii^2+1;\n"
    script += "ideal E="+source+","+text(h*gate-1)+"; ideal G=slimgb(E);\n"
    for f in targets:
        script += "if(reduce(poly("+text(f)+"),G)!=0){ERROR(\"missing target\");}\n"
    for j,f in enumerate(units):
        script += "ideal C"+str(j)+"=G,"+text(f)+";\n"
        script += "if(reduce(poly(1),slimgb(C"+str(j)+"))!=0){ERROR(\"missing unit\");}\n"
    script += 'print("B2S_POSITIVE_MEMBERSHIPS");quit;\n'
    exe = os.environ.get("AS4_SINGULAR") or shutil.which("Singular")
    if not exe:
        exe = next(str(p) for p in map(Path,["/workspace/as4-cas/root/usr/bin/Singular",
                                              "/tmp/as4_exception_pkg/usr/bin/Singular"]) if p.is_file())
    env = os.environ.copy()
    libdir = Path(exe).resolve().parents[1]/"lib/x86_64-linux-gnu"
    if libdir.is_dir():
        env["LD_LIBRARY_PATH"] = str(libdir)+os.pathsep+env.get("LD_LIBRARY_PATH","")
    result = subprocess.run([exe,"-q"],input=script,text=True,capture_output=True,check=True,
                            env=env,timeout=120)
    assert "B2S_POSITIVE_MEMBERSHIPS" in result.stdout and not any(
        q.lstrip().startswith("?") for q in result.stdout.splitlines()),result.stdout


def symmetric_gate(M):
    out = M[:,[0,2,4]].copy()
    out[:,1] += M[:,6]
    return out


def cubic_obstruction(F):
    coeffs = sp.symbols("c:27")
    at = lambda a,b,c: coeffs[9*a+3*b+c]
    equations = []
    for f in [at,lambda a,b,c:at(b,c,a)]:
        for a in range(3):
            equations += [f(a,0,1)+f(a,1,0),f(a,2,2),f(a,1,1)+f(a,1,2)+f(a,2,1)]
    K = sp.Matrix.hstack(*sp.linear_eq_to_matrix(equations,coeffs)[0].nullspace())
    u = sp.symbols("u:"+str(K.cols))
    U = K*sp.Matrix(u)
    left = sp.Matrix(3,9,list(U))
    right = sp.Matrix([[U[9*a+3*b+c] for a,b in product(range(3),repeat=2)] for c in range(3)])
    M = left.col_join(right)
    gate = symmetric_gate(left+i*right).det(method="domain-ge")
    minors = {M.extract(rows,cols).det(method="domain-ge") for rows in combinations(range(6),4)
              for cols in combinations(range(9),4)}
    memberships(u,minors,gate,[u[6]+u[10],u[5]+u[9]],[u[10]])
    words = ["w"+"".join(w) for w in product("xyz",repeat=3)]
    rho = {v[1]:0,v[3]:0}
    fvalues = sp.Matrix([F[w].subs(rho) for w in words])
    eye = sp.eye(K.cols)
    inds = [next(n for n in range(K.rows) if K.row(n)==eye.row(j)) for j in range(K.cols)]
    values = fvalues[inds,:]
    assert (K*values-fvalues).applyfunc(sp.expand)==sp.zeros(27,1)
    assert sp.expand(values[6]+values[10])==-v[2]-i*v[9]
    assert sp.expand(values[5]+values[9])==-i*v[6]-i*v[8]
    assert values[10]==-v[2]


def parameters(b, u, a=A, t=n):
    c7 = u**2+(i-1)*b*u
    c5 = 2*b**2-c7-(i+1)*b*u
    c4 = -i*c5-2*i*c7-(2*i-2)*b*u+2*i*b**2
    c11 = -2*(1-i)*c7*(u+i*b)
    return dict(zip(v,[b,0,1,0,c4,c5,u,c7,-u,i,t,c11])) | {A:a,B:b}


def final_parameters(b,u):
    a = 4*i*u**2+(-5-3*i)*b*u+(1-i)*b**2
    t = 10*i*u**4+(-33-7*i)*b*u**3+(14-39*i)*b**2*u**2+(20+8*i)*b**3*u+(-1+3*i)*b**4
    return parameters(b,u,a,t)


def phase_reduction(F,b):
    partial = {B:b,v[1]:0,v[2]:1,v[3]:0,v[8]:-v[6],v[9]:i}
    M = sp.Matrix([[sp.expand(F[r+c].xreplace(partial)) for c in hwords] for r in wwords])
    D = symmetric_gate(M[:3,:]+M[3:,:])
    pivot = [2,5]
    columns = [5,7]
    residual = M-M[:,columns]*M.extract(pivot,columns).inv()*M[pivot,:]
    residual = residual.extract([0,1,3],[0,1,2,6])
    minors = [residual.extract(a,b0).det() for a in combinations(range(3),2)
              for b0 in combinations(range(4),2)]
    expect = parameters(b,v[6])
    memberships([v[j] for j in [11,4,5,7,6,0]],minors,D.det(method="domain-ge"),
                [v[j]-expect[v[j]] for j in [0,4,5,7,11]])
    vals = parameters(b,l)
    Fn = {w:sp.expand(f.xreplace(vals)) for w,f in F.items()}
    H = sp.Matrix([[Fn["w"+r+c]+Fn[r+"w"+c] for c in hwords] for r in "xyz"])
    D = symmetric_gate(H)
    gate = sp.factor(D.det(),extension=i)
    assert sp.expand(gate-(8+8*i)*(l+i*b)**4)==0
    U = sp.eye(9)[:,[0,2,4]]
    U[:,1] += sp.eye(9)[:,6]
    P = (sp.eye(9)*gate-U*D.adjugate()*H).applyfunc(sp.expand)
    assert (H*P).applyfunc(sp.expand)==sp.zeros(3,9)
    horizontal = sp.Matrix([[Fn[r+c] for c in hwords] for r in hwords])
    constraints = (P.T*horizontal*P).applyfunc(sp.expand)
    eqs = list(dict.fromkeys(constraints[a,c] for a,c in combinations(range(9),2) if constraints[a,c]))
    matrix,rhs = sp.linear_eq_to_matrix(eqs,[A,n])
    full = final_parameters(b,l)
    assert (matrix*sp.Matrix([full[A],full[v[10]]])-rhs).applyfunc(sp.expand)==sp.zeros(len(eqs),1)
    minors = [matrix.extract(js,[0,1]).det(method="domain-ge") for js in combinations(range(matrix.rows),2)]
    g = sp.Poly(sp.gcd_list(minors,extension=i),l,extension=i).monic()
    assert g==sp.Poly((l+i*b)**g.degree(),l,extension=i)


def check_hilbert(F,b):
    field = GaussianMultivariateFunctionField(l)
    vals = final_parameters(b,l)
    native = {w:field(sp.expand(f.xreplace(vals))) for w,f in F.items()}
    words = list(product(range(4),repeat=2))
    rules = {}
    @lru_cache(None)
    def reduction_site(w):
        for a in range(len(w)):
            for j in range(a+2,len(w)+1):
                middle = w[a:j]
                if middle in rules:
                    return w[:a],middle,w[j:]
        return None
    def shifted(out,terms,pre,post,mult):
        for w,c in terms.items():
            word = pre+w+post
            value = out.get(word,field.zero)+mult*c
            if value:
                out[word]=value
            else:
                out.pop(word,None)
    def insert(poly):
        remainder = {}
        while poly:
            w = max(poly)
            c = poly.pop(w)
            site = reduction_site(w)
            if site is None:
                remainder[w]=c
                continue
            pre,middle,post = site
            shifted(poly,rules[middle],pre,post,c)
        if remainder:
            lead = max(remainder)
            coeff = remainder.pop(lead)
            rules[lead] = {q:-v0/coeff for q,v0 in remainder.items()}
            reduction_site.cache_clear()
    for q in ["xx","xz","yy","yw","xw","zw"]:
        relation = {}
        for word in words:
            w = "".join("xyzw"[j] for j in word)
            c = native[w+q]
            if q!=q[::-1]:
                c += native[w+q[::-1]]
            if c:
                relation[word]=c
        insert(relation)
    for degree,expected in enumerate([20,35,56,88],start=3):
        old = list(rules)
        for a,b0 in product(old,repeat=2):
            size = len(a)+len(b0)-degree
            if not 0<size<min(len(a),len(b0)) or a[-size:]!=b0[:size]:
                continue
            p = {}
            shifted(p,rules[a],(),b0[size:],field.one)
            shifted(p,rules[b0],a[:-size],(),-field.one)
            insert(p)
        assert sum(reduction_site(w) is None for w in product(range(4),repeat=degree))==expected


if __name__=="__main__":
    quartic = word_model("zw")
    assert all(quartic[w].subs({v[1]:0,v[3]:0})==0 for w in quartic if w.count("w")>=2)
    cubic_obstruction(quartic)
    for b in [0,1]:
        phase_reduction(quartic,b)
        check_hilbert(quartic,b)
    print("PASS both projected charts of the wzw=0 locus: all closed sixth dimensions at least 88")
