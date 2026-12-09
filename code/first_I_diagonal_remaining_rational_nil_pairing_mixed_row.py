"""Fresh mixed row functional to cover the finite two-chart residue.

Actual returned coordinates100/40000bits; scalar formulas1600/250000bits,
120s stages/600s/2GiB. This does not assert AS or closed coverage.
"""
import json,signal,time,resource
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run(c=1):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda x:K(GaussianMultivariateFraction(K.native,x.real,x.imag,x.den));G=Algebra(K,[[[lift(x)for x in row]for row in rows]for rows in E.table],[lift(x)for x in E.q]);cv=lambda x:Element(G,[lift(z)for z in x.values]);WW=[[cv(x)for x in row]for row in W];vp,vm,ee,ff=[list(map(cv,v))for v in[up,um,ep,em]];total=lambda xs:sum(xs,G.zero);part=[[[total(vp[i]*WW[4*i+j][4*b+d]for i in range(4))for d in range(4)]for b in range(4)]for j in range(4)];M=[[total(part[j][b][d]*ee[d]for d in range(4))for j in range(4)]for b in range(4)];r=M[0];s=[M[1][j]+c*M[3][j]for j in range(4)];x=[r[2]*s[3]-r[3]*s[2],G.zero,r[3]*s[0]-r[0]*s[3],r[0]*s[2]-r[2]*s[0]];flat={4*j+k:a for j,b in enumerate(x)for k,a in enumerate(b.values)};out,scale=primitive(flat,K);x=[Element(G,[out[4*j+k]for k in range(4)])for j in range(4)];assert any(x)and all(not total(a*b for a,b in zip(row,x))for row in M);L=[[total(part[j][b][d]*x[j]for j in range(4))for d in range(4)]for b in range(4)];assert all(not total(L[b][d]*v[d]for d in range(4))for b in range(4)for v in[vp,ee]);assert all(not total(v[b]*L[b][d]for b in range(4))for d in range(4)for v in[vm,ff]);pair=[[total(v[b]*L[b][d]*z[d]for b in range(4)for d in range(4))for z in[vm,ff]]for v in[vp,ee]]
    def leaf(x):return B(GaussianMultivariateFraction(B.native,x.real,x.imag,x.den))
    def actual(x):return Element(E,[leaf(z)for z in x.values])
    enc=lambda x:[encode(z)for z in actual(x).values];report={'status':'EXACT_ORIGINAL_MIXED_ROW_PAIRING_ONLY_NO_CLOSED_COVER_OR_AS_CLAIM','c':c,'functional_rows':'row0,row1+c*row3 of original K','functional':[enc(z)for z in x],'L':[[enc(z)for z in row]for row in L],'pairing':[[enc(z)for z in row]for row in pair],'all_original_K_and_parent_kernel_products_exact':True,'accepted_degrees':B.max_degrees,'scalar_degrees':K.max_degrees,'seconds':time.monotonic()-start};chart=4+c-1;(ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_chart{chart}_witnesses.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'c',c,'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 1)
