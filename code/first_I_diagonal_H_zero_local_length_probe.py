"""Exact generic local test at the H-zero marked Pzero section; discovery."""
import json, signal, time
import sympy as sp
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField, NativeQuadraticFraction, GaussianMultivariateFraction
from first_I_diagonal_H_zero_Pzero_point import make
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT, archive


def run():
    start=time.monotonic();B,E,z,n,t,h,S,F,U,previous=make();signal.alarm(120)
    K=ScalarField(B.parameters[0])
    def lift(a):return K(GaussianMultivariateFraction(K.native,a.real,a.imag,a.den))
    Q=NativeQuadraticFunctionField(K,lift(t*t-4))
    def convert(c):return NativeQuadraticFraction(Q,lift(c.a),lift(c.b))
    ss,ff,uu,hh,tt=map(convert,[S,F,U,h,E(t)])
    rows=[]
    old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz')
    for co in old['source_conics_after_exact_content_divisions']:
        rows.append({tuple(m):sum((Q(K(sp.Rational(c)))*hh**a*tt**b for(a,b),c in cs),Q.zero)for m,cs in co})
    coords=[ss,ff,uu];jac=[]
    for row in rows:
        jac.append([sum((m[j]*c*ss**(m[0]-int(j==0))*uu**(m[2]-int(j==2)) for m,c in row.items()if m[j]),Q.zero)for j in [0,2]])
    determinant=jac[0][0]*jac[1][1]-jac[0][1]*jac[1][0]
    report={'status':'EXACT_H_ZERO_PZERO_SECTION_LOCAL_JACOBIAN','previous':previous,'affine_chart_F':encode(ff),'Jacobian':[[encode(c)for c in row]for row in jac],'determinant':encode(determinant),'determinant_nonzero':bool(determinant),'scalar_max_degree':K.max_degrees,'seconds':time.monotonic()-start}
    (ROOT/'work/first_I_diagonal_H_zero_local_length_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('LOCAL_JACOBIAN_NONZERO',bool(determinant),'degree',K.max_degrees,'seconds',time.monotonic()-start,flush=True);signal.alarm(0)
    return B,E,z,n,t,h,S,F,U,rows,Q,report


if __name__=='__main__':run()
