"""Exact positive P identity among seven original cubic nil minors.

Discovery only until adopted: all ten cubic coefficients are checked.
Scalar1600degree/250000bits/100000terms/1mproducts,120s/600s/2GiB.
"""
import json,signal,time,resource
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);h,u=sp.symbols('h u');K=ScalarField(h,u);r=json.loads((ROOT/'work/first_I_diagonal_remaining_nil_cubic_positive_module_probe.json').read_text())
    def decode(c):
        p=lambda data:K.context.from_dict({tuple(m):fmpq(v)for m,v in data});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
    columns=[[decode(c)for c in col]for col in r['primitive_columns']];target=list(map(decode,r['primitive_main_P']));scales=list(map(decode,r['column_scalars']));ps=decode(r['main_P_scalar']);p=1009
    def sample(c):
        ev=lambda q:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(628,int(m[1]),p)for m,a in q.to_dict().items())%p
        return(ev(c.real)+469*ev(c.imag))*pow(ev(c.den),-1,p)%p
    finite=[[sample(c)for c in col]for col in columns[:20]];M=nmod_mat(list(map(list,zip(*finite))),p);red,rank=M.rref();assert rank==7;ix=[next(j for j in range(20)if red[i,j])for i in range(rank)];red2,rank2=nmod_mat([finite[j]for j in ix],p).rref();assert rank2==7;rows=[next(j for j in range(10)if red2[i,j])for i in range(7)];A=[[columns[j][i]for j in ix]+[target[i]]for i in rows];previous=K.one;swaps=[]
    for k in range(6):
        pivot=next(i for i in range(k,7)if A[i][k]);swaps.append([k,pivot]);A[k],A[pivot]=A[pivot],A[k];z=A[k][k]
        for i in range(k+1,7):
            for j in range(k+1,8):A[i][j]=(z*A[i][j]-A[i][k]*A[k][j])/previous
            A[i][k]=K.zero
        previous=z;print('POSITIVE_CUBIC_P_BAREISS_PIVOT',k,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True)
    x=[K.zero]*7
    for i in range(6,-1,-1):x[i]=(A[i][7]-sum((A[i][j]*x[j]for j in range(i+1,7)),K.zero))/A[i][i]
    assert all(sum((columns[j][i]*w for j,w in zip(ix,x)),K.zero)==target[i]for i in range(10));weights=[ps*w/scales[j]for j,w in zip(ix,x)];assert all(sum((columns[j][i]*scales[j]*w for j,w in zip(ix,weights)),K.zero)==ps*target[i]for i in range(10));poles={}
    for w in weights:
        unit,fac=w.den.factor();q=K.native.polynomial_one*unit
        for f,e in fac:q*=f**int(e);poles[str(f)]=f
        assert q==w.den
    report={'status':'EXACT_POSITIVE_MAIN_P_CUBIC_IDENTITY_AMONG_ORIGINAL_NIL3_MINORS_NO_CONIC_REMAINDER','selected_nil_minor_columns':ix,'selected_cubic_rows':rows,'selected_original_nil_row_triples':[r['column_labels'][j]['nil_rows']for j in ix],'actual_original_weights':[encode(w)for w in weights],'all10_original_cubic_coefficients_exact':True,'no_conic_multiples_used':True,'all_final_weight_poles':sorted(poles),'Bareiss_swaps':swaps,'scalar_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_nil_cubic_P_membership_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'poles',sorted(poles),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
