"""Recover the whole transverse second-net Pfaffian surface and its intrinsic group action."""
import os
from pathlib import Path
import shutil
import subprocess

import sympy as S

from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from verify_scalar_quarter_rank_drop_transverse_nets import fixed,h,v,w


def verify_memberships(variables, sources, targets):
    path = os.environ.get("AS4_SINGULAR") or shutil.which("Singular")
    if not path:
        path = next(str(p) for p in map(Path,["/workspace/as4-cas/root/usr/bin/Singular",
                                               "/tmp/as4_exception_pkg/usr/bin/Singular"]) if p.is_file())
    def fmt(expr):
        return str(expr).replace("**","^")
    source = "ring R=0,("+",".join(map(str,variables))+"),dp;\nideal F="+",".join(map(fmt,sources))+";\n"
    source += "ideal G=slimgb(F);\n"
    for target in targets:
        source += 'if(reduce(poly('+fmt(target)+'),G)!=0){ERROR("native membership");}\n'
    source += 'print("ALL_NATIVE_SURFACE_TARGETS");quit;\n'
    env = os.environ.copy()
    lib = Path(path).resolve().parents[1]/"lib/x86_64-linux-gnu"
    if lib.exists():
        env["LD_LIBRARY_PATH"] = str(lib)+os.pathsep+env.get("LD_LIBRARY_PATH","")
    result = subprocess.run([path,"-q"],input=source,text=True,env=env,capture_output=True,check=True,timeout=100)
    assert "ALL_NATIVE_SURFACE_TARGETS" in result.stdout
    assert not any(row.lstrip().startswith("?") for row in result.stdout.splitlines()),result.stdout


def image(poly,values):
    result = 0
    for monomial,coefficient in poly.to_dict().items():
        val = S.Rational(str(coefficient))
        for j,n in enumerate(monomial[:-1]):
            if n:
                val *= values[j]**n
        result += val
    return S.expand(result)


def check():
    model = fixed(2,(0,0,1))
    native = native_pfaffians(model["kernel"],(w,))
    quartics = [f for _,f in native["sources"] if f]
    gate_orig = v[11]**2-v[1]**2-2*v[1]*v[5]
    verify_memberships([*v,h],[*quartics,"h*("+str(native["SS"])+")-1"],
                       [v[j] for j in (0,3,6,9,10)]+[2*v[4]+v[11],v[8]*h*gate_orig-1,
                        v[2]*(v[1]+v[7]+2*v[5])+2*v[8]*v[5]])
    b,k,c,d,t = S.symbols("bb kk cc dd tt")
    values = [0,b,t,0,-d/2,k,0,c,1,0,0,d]
    params = (b,k,c,d,t)
    originals = set()
    for polynomial in quartics:
        normalized = image(polynomial,values)
        if normalized:
            originals.add(S.Poly(normalized,*params).monic().as_expr())
    gate = d**2-b**2-2*b*k
    surface = t**2*(t-1)*(d**2-c**2)+4*k*t*c+4*k**2*(t+1)
    verify_memberships([*params,h],[*originals,h*gate-1],[surface])
    sub = {b:-c-2*k-2*k/t}
    # Division over QQ in all four variables checks the return direction at every fiber.
    for expr in originals:
        numerator = S.cancel(expr.subs(sub)).as_numer_denom()[0]
        _,remainder = S.div(numerator,surface,d,c,k,t,domain=S.QQ)
        assert remainder==0
    pf = image(native["SS"],values)
    numerator = S.cancel((pf-gate).subs(sub)).as_numer_denom()[0]
    assert S.div(numerator,surface,d,c,k,t,domain=S.QQ)[1]==0

    vec = model["kernel"]*S.Matrix(v)
    C = S.zeros(12)
    for (i,j),x in zip(PAIRS,vec):
        C[i,j],C[j,i]=x,-x
    frame = model["frame"]
    pivots = list(frame.T.rref()[1])
    mu = S.Symbol("mu",nonzero=True)
    group = [S.diag(1,mu,mu,1),S.diag(-1,1,1,1),S.eye(4)[:,[0,2,1,3]]]
    expected = [(t,b/mu**2,k/mu**2,c/mu**2,d/mu**2),(t,-b,-k,-c,d),
                (1/t,c/t,-(b+2*k+c)/(2*t),b/t,-d/t)]
    for gen,expect in zip(group,expected):
        matrix = S.kronecker_product(gen,gen)*frame
        action = frame[pivots,:].inv()*matrix[pivots,:]
        assert frame*action==matrix
        new = action*C*action.T
        coords = [new[PAIRS[j]].subs(dict(zip(v,values))) for j in model["free_rows"]]
        assert all(S.cancel(coords[j]/coords[8]-x)==0 for j,x in zip((2,1,5,7,11),expect))
    ratio = S.Symbol("s")
    cc = 4*k/((t-1)*(1-ratio**2))-2*k/t
    dd = ratio*(cc+2*k/t)
    assert S.factor(surface.subs({c:cc,d:dd}))==0
    assert S.factor(gate.subs(sub).subs({c:cc,d:dd})+
                    2*k*(t+1)*(cc+2*k/t)/(t-1))==0
    print("PASS full transverse second-net surface: every native fiber in both directions and all three automorphisms")


if __name__=="__main__":
    check()
