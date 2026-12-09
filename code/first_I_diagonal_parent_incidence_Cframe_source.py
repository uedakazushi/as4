"""Exact descended original C*g parent source, with kappa=i*k.

Full original twelve phase variables; neither normal nil nor ThreeL.
Native100degree/40000bits/100000terms/1000000products,120s/600s/2GiB.
Discovery source only; no exclusion or AS sufficiency claim.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s b c k'));n,s,b,c,k=[K(a)for a in K.parameters];zero,one=K.zero,K.one;ii=K('I');r=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'))
    def dec(q):
        pol=lambda a:K.context.from_dict({tuple(m)+(0,0,0):fmpq(v)for m,v in a})
        return K(GaussianMultivariateFraction(K.native,pol(q['real']),pol(q['imag']),pol(q['den'])))
    F=[[dec(a)for a in row]for row in r['actual_descended_frame']];cr=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'));Cb=[[[dec(a)for a in row]for row in C]for C in cr['new_C_basis']];v=[zero,s-2,zero,one];e=[one,b,c,zero];kap=ii*k
    g=[sum((((1-kap)*v[a]*e[d]-(1+kap)*e[a]*v[d])*F[4*a+d][j]for a,d in itertools.product(range(4),repeat=2)),zero)/ii for j in range(12)];assert all(not a.imag for a in g)
    M=[[sum((Cb[j][a][d]*g[d]for d in range(12)if g[d]and Cb[j][a][d]),zero)for j in range(12)]for a in range(12)];assert all(not a.imag for row in M for a in row)
    out={'status':'EXACT_ORIGINAL_PARENT_LINEAR_INCIDENCE_SOURCE_NO_EXCLUSION','parameters':['n','s','b','c','k'],'kappa':'i*k','nil_vector':['0','s-2','0','1'],'parent_projective_chart':['1','b','c','0'],'g_div_i':[encode(a)for a in g],'original_parent_phase_matrix':[[encode(a)for a in row]for row in M],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-start};assert time.monotonic()-start<120;signal.alarm(0);(ROOT/'work/first_I_diagonal_parent_incidence_Cframe_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-start,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
