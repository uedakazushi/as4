"""Native Pfaffian and Hilbert checks on transverse rank-drop flags, over characteristic zero."""
from itertools import combinations
import os
from pathlib import Path
import shutil
import subprocess

import sympy as S

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_parameter_degree_hilbert import hilbert
from scalar_quarter_fixed_projection_kernel import PAIRS, Y, reconstruct
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel

a,b,c,d = Y
w = S.Symbol("w",real=True)
p,q,r,z,h = S.symbols("p q r z h")
v = S.symbols("v:12")
base = [a*b,a*c,a*d]


def fixed(net, correction):
    basis = [b*d,c*d,b*c+d*d] if net==1 else [b*c,(b-c)*d,d*d]
    return reconstruct(base+[Q+u*a*a for u,Q in zip(correction,basis)],bordered=False)


def membership(model, targets, parameter=False):
    original = native_pfaffians(model["kernel"],(w,))
    native = sorted({str(eq) for _,eq in original["sources"] if eq})
    native.append("h*("+str(original["SS"])+")-1")
    variables = [*map(str,v),"h"]+(["w"] if parameter else [])
    script = "ring k=0,("+",".join(variables)+"),dp;\n"
    script += "ideal I="+",".join(native)+";\nideal G=slimgb(I);\n"
    for target in targets:
        expr = str(S.expand(target)).replace("**","^")
        script += 'if(reduce(poly('+expr+'),G)!=0){ERROR("target");}\n'
    script += 'print("EXACT_RANK_DROP_MEMBERSHIPS");quit;\n'
    executable = os.environ.get("AS4_SINGULAR") or shutil.which("Singular")
    if not executable:
        for candidate in ["/workspace/as4-cas/root/usr/bin/Singular","/tmp/as4_exception_pkg/usr/bin/Singular"]:
            if Path(candidate).is_file():
                executable = candidate
                break
    assert executable, "Set AS4_SINGULAR to the Singular executable"
    lib = Path(executable).resolve().parents[1]/"lib/x86_64-linux-gnu"
    env = os.environ.copy()
    if lib.is_dir():
        env["LD_LIBRARY_PATH"] = str(lib)+os.pathsep+env.get("LD_LIBRARY_PATH","")
    result = subprocess.run([executable,"-q"],input=script,text=True,capture_output=True,
                            env=env,timeout=100,check=True)
    assert "EXACT_RANK_DROP_MEMBERSHIPS" in result.stdout
    assert not any(line.lstrip().startswith("?") for line in result.stdout.splitlines()), result.stdout


def relations(model, phases, value=None):
    entries = model["kernel"]*S.Matrix([phases.get(j,0) for j in range(12)])
    frame = model["frame"] if value is None else model["frame"].subs(w,value)
    if value is not None:
        entries = entries.subs(w,value)
    matrix = S.zeros(12)
    for (i,j),entry in zip(PAIRS,entries):
        matrix[i,j],matrix[j,i] = entry,-entry
    ss = matrix[:6,:6]
    graph = (matrix[:,:6]*ss.inv()).applyfunc(S.factor)
    assert (matrix-graph*ss*graph.T).applyfunc(S.cancel)==S.zeros(12)
    return (frame*graph).applyfunc(S.factor)


def degree_four(R, parameter, expected):
    field = GaussianMultivariateFunctionField(parameter,S.Symbol("aux"))
    rows = [[(j//4,j%4,field(co)) for j,co in enumerate(row) if co] for row in R.T.tolist()]
    dimensions,_ = hilbert(rows,field,4)
    assert dimensions==[1,4,10,20,expected]


def word_matrix(rows):
    M = S.zeros(16,len(rows))
    for j,row in enumerate(rows):
        for word,co in row.items():
            i,k = ["abcd".index(x) for x in word]
            M[4*i+k,j] = co
    return M


def check():
    for net,correction in [(1,(0,0,1)),(1,(1,0,1)),(2,(1,0,0)),(2,(0,1,0)),(2,(1,0,1))]:
        membership(fixed(net,correction),[1])

    family = reconstruct_unit_kernel(base+[b*d,c*d+a*a,b*b-c*c+d*d+w*a*a],(w,),())
    assert family["kernel"].cols==12
    membership(family,[v[j] for j in (1,2,4,5,6,7)]+[
        v[0]-v[3], w*v[8]-2*v[9],w*v[3]+2*v[10],v[3]*v[10]+v[11]**2,
        v[9]**2+v[10]**2,32*v[3]*v[8]**2*h-1],True)
    for sign in [-1,1]:
        e = sign*S.I
        phases = {0:1,3:1,8:e,9:p*p*e,10:-p*p,11:p}
        degree_four(relations(family,phases,2*p*p),p,36)
        degree_four(relations(family,{0:1,3:1,8:e},0),p,36)
    special = relations(family,{0:1,3:1,8:q},0)
    I = S.I
    leads = [{"ab":(1-I)/2,"ba":(1+I)/2},{"ac":(1-I)/2,"ca":(1+I)/2},
             {"ad":(1+I)/2,"da":(1-I)/2}]
    assert special==word_matrix(leads+[
        {"bd":S.Rational(1,2),"db":S.Rational(1,2),"cd":I/(2*q),"dc":-I/(2*q)},
        {"aa":1,"bd":I/(2*q),"db":-I/(2*q),"cd":S.Rational(1,2),"dc":S.Rational(1,2)},
        {"bb":1,"bc":-I*q,"cb":I*q,"cc":-1,"dd":1}])

    axis = fixed(1,(1,0,0))
    membership(axis,[v[j] for j in (0,1,3,7,8,9)]+[
        v[4]-v[10],v[2]+v[6],2*v[6]**2*v[10]*h+1,
        v[5]**2+(2*v[6]-4*v[10])*v[11],
        (v[6]**2+4*v[10]**2)*v[5],(v[6]**2+4*v[10]**2)*v[11]])
    def axis_model(t,m,n):
        return relations(axis,{2:-t,4:1,5:m,6:t,10:1,11:n})
    for e in (2*I,-2*I):
        degree_four(axis_model(e,z,z*z/(4-2*e)),z,37)
    ordinary = axis_model(r,0,0)
    expected = word_matrix(leads+[
        {"aa":1,"bd":(r+2*I)/(2*r),"db":(r-2*I)/(2*r)},
        {"cd":(r-2*I)/(2*r),"dc":(r+2*I)/(2*r)},
        {"bc":I*(r-2*I)/4,"cb":-I*(r+2*I)/4,"dd":1}])
    assert (ordinary-expected).applyfunc(S.cancel)==S.zeros(16,6)
    print("PASS transverse rank drop: all first-net fibers and three empty second-net projections")


if __name__=="__main__":
    check()
