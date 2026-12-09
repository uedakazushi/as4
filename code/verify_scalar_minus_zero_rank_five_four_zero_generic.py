"""Four-plane filtration on the nonexceptional zero-self double cover (Singular 4)."""
from itertools import combinations
import os
import shutil
from pathlib import Path
import subprocess
import tempfile

import sympy as sp

from verify_scalar_minus_zero_rank_five_four_zero_cross import tensor

r,v,q,h = sp.symbols("r v q h")
square_den = 1+r**2*v**2
cover = square_den*h**2-r**2-v**2
slope = v*(v**2-1)*(r-1)**2
center = r*(v**2-1)**2+2*(r**2+1)*v**2
excluded = slope*(q**2-1)+2*center*q


def polynomial_columns():
    zeta = q*(r-1)/(r+1)
    W = tensor(r,zeta,v*(r-1))
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    columns = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    # A common unit on the chart clears every denominator.
    return (4*q*(r+1)*columns).applyfunc(lambda e:sp.Poly(sp.cancel(e),q,r,v).as_expr())


def encode(expr):
    return str(expr).replace("**","^").replace(" ","")


def matrix_code(name,A):
    entries = ",".join(encode(e) for e in A)
    return f"matrix {name}[{A.rows}][{A.cols}]={entries};\n"


def minor(rows,cols):
    def indices(items):
        return "intvec("+",".join(str(i+1) for i in items)+")"
    return f"det(submat(M,{indices(rows)},{indices(cols)}))"


def run_singular(source,marker):
    with tempfile.TemporaryDirectory() as directory:
        program = Path(directory)/"verify.sing"
        program.write_text(source+'\n"'+marker+'";quit;\n')
        binary = os.environ.get("AS4_SINGULAR") or shutil.which("Singular")
        environment = os.environ.copy()
        if not binary:
            # The repository documents this checksum-pinned, non-system install.
            prefix = Path("/tmp/as4-singular/usr")
            binary = str(prefix/"bin"/"Singular")
            if not Path(binary).is_file():
                raise RuntimeError("Install Singular or set AS4_SINGULAR; see research/audits/LOCAL_SINGULAR_SETUP.md")
            library = str(prefix/"lib"/"x86_64-linux-gnu")
            environment["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None,[library,environment.get("LD_LIBRARY_PATH")]))
            environment["SINGULARPATH"] = str(prefix/"share"/"singular"/"LIB")
            environment["SINGULAR_PROCS_DIR"] = str(prefix/"libexec"/"x86_64-linux-gnu"/"singular"/"MOD")
        result = subprocess.run([binary,"-q",str(program)],text=True,stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT,check=True,env=environment)
    assert marker in result.stdout.splitlines() and not any(
        line.lstrip().startswith("?") or "error occurred" in line for line in result.stdout.splitlines()
    ),result.stdout
    return result.stdout


def upper_bound(M,size):
    # This point only chooses a pivot. Its nonvanishing is checked in the quotient ring.
    sample = M.subs({r:2,v:0,q:3,h:2})
    rows = sample.T.rref()[1][:size]
    cols = sample[list(rows),:].rref()[1][:size]
    assert len(rows)==len(cols)==size
    code = matrix_code("M",M)
    code += f'if(reduce({minor(rows,cols)},H)==0){{ERROR("zero pivot");}}\n'
    for i in range(M.rows):
        if i in rows:
            continue
        for j in range(M.cols):
            if j not in cols:
                bordered = minor((*rows,i),(*cols,j))
                code += f'if(reduce({bordered},H)!=0){{ERROR("upper rank");}}\n'
    return code+"kill M;\n"


def lower_bound(M,choices,units,header):
    # Cancel only factors inverted on the parameter chart. Each reduction then
    # preserves the ideal of the minors together with the double-cover equation.
    source = header+matrix_code("M",M)
    source += "ideal units="+",".join(map(encode,units))+";\n"
    source += """
proc removeUnits(poly p,ideal us){
  if(p==0){return(0);}
  int j;
  for(j=1;j<=size(us);j++){
    while(reduce(p,std(ideal(us[j])))==0){p=p/us[j];}
  }
  return(p);
}
ideal J=H; ideal T=std(J); poly d;
"""
    marker = "VERIFIED LOWER"
    for rows,cols in choices:
        source += f"d=reduce(removeUnits({minor(rows,cols)},units),T);\n"
        source += 'if(d!=0){J=J,removeUnits(d,units);T=std(J);}\n'
        source += f'if(T[1]==1){{"{marker}";quit;}}\n'
    source += f"""
int ii;
for(ii=1;ii<=size(units);ii++){{
  T=sat(T,ideal(units[ii]))[1];
  if(T[1]==1){{"{marker}";quit;}}
}}
ERROR("minors have a common zero after localization");
"""
    run_singular(source,marker)


def verify():
    assert sp.expand((1+v**2)**2*square_den*(r**2+v**2)-center**2-slope**2)==0
    assert sp.cancel(excluded.subs({q:1/q,v:-v},simultaneous=True)-excluded/q**2)==0
    assert sp.cancel(excluded.subs(r,1/r)-excluded/r**2)==0
    assert sp.cancel(excluded.subs(v,sp.I/r)-slope.subs(v,sp.I/r)*(q+sp.I)**2)==0
    assert sp.cancel(excluded.subs(r,sp.I)-2*sp.I*(v**2-1)*(v-q)*(v*q+1))==0
    C = polynomial_columns()
    x,y,P,Q = [sp.eye(4)[:,j] for j in range(4)]
    def left(a):
        return sp.kronecker_product(a.T,sp.eye(4))*C
    def right(a):
        return sp.kronecker_product(sp.eye(4),a.T)*C
    z,other = Q+h*P,Q-h*P
    w1 = -(r-1)*(v-1)*x/2-P+Q
    w2 = (1-h)*square_den*(v+1)*x-(1+h)*square_den*(v-1)*y+2*(r+1)*(v**2-1)*P
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    header = 'ring S=0,(h,q,r,v),dp;\nLIB "elim.lib";\noption(redSB);\n'
    header += "ideal H=std(ideal("+encode(cover)+"));\n"
    upper = header
    points = [(x,x),(y,y),(z,other),(other,z)]
    for point,partner in points:
        upper += matrix_code("N",partner.T*left(point))
        upper += 'if(size(ideal(reduce(N,H)))!=0){ERROR("zero product");}kill N;\n'
    plane_matrices = [sp.Matrix.vstack(left(a),left(b)) for a,b in planes]
    for M in plane_matrices:
        upper += upper_bound(M,5)
    for src,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        upper += upper_bound(sp.Matrix.vstack(left(src),*[a.T*left(extra) for a in plane]),3)
    # Primitive mixed relations from the zero-cross slice, times the unit r+1.
    zeta = q*(r-1)/(r+1)
    A,B,L = (r+1)**2*zeta,(r-1)**2,r**2-1
    blocks = [[-A-B,-L*(zeta+1),-A+B,-L*(zeta-1)],
              [A-B,A+B,L*(zeta-1),L*(zeta+1)]]
    for j,(ids,block) in enumerate(zip([(8,9,12,13),(2,3,6,7)],blocks)):
        assert sp.cancel(sp.Matrix(2,2,block).det()-(2*j-1)*8*r*zeta*L)==0
        T = sp.zeros(16,1)
        for index,entry in zip(ids,block):
            T[index] = sp.cancel((r+1)*entry)
        upper += upper_bound(C.row_join(T),6)
    run_singular(upper,"VERIFIED UPPER")
    units = [r,r-1,r+1,v,v-1,v+1,q,r**2+1,r**2+v**2,square_den,excluded]
    for i,(point,partner) in enumerate(points):
        rows = [(1,2,3),(0,2,3),(0,1,2),(0,1,2)][i]
        columns = [(0,1,5),(0,2,5),(0,3,5)]
        columns.extend(c for c in combinations(range(6),3) if c not in columns)
        for M in (left(point),right(point)):
            lower_bound(M[list(rows),:],[(range(3),c) for c in columns],units,header)
    witnesses = ["12346,01234 12346,01245 12346,01345",
                 "01234,01234 01234,01245 01234,01345 01235,01245 01235,01345",
                 "02345,01234 02345,01245",
                 "01267,01234 01267,01235 01467,01234 01467,01235"]
    for M,indices in zip(plane_matrices,witnesses):
        choices = [tuple(tuple(map(int,part)) for part in item.split(",")) for item in indices.split()]
        lower_bound(M,choices,units,header)


if __name__=="__main__":
    verify()
    print("PASS: localized four-plane filtration off the quadratic growth divisor")
