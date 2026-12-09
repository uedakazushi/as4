"""Bounded fraction-free Macaulay matrices for the actual conics/Pfaffian.

120s/2GiB, polynomial parameterdegree100/40000bits at every stored entry.
The matrices are21x21 and5x5. No full minor-row RREF is performed.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from first_I_reflected_regular_points import ROOT,archive
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_hi_native_quotient import Arithmetic,gaussian_poly,field_bounds,encode_field
from first_I_hi_quartic_coefficient_algebra import decode_field
from first_I_hi_closed_discriminants import compute as closed_compute


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));disc=closed_compute();signal.alarm(max(1,int(120-(time.monotonic()-start))))
    T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);E=B((T*(T-2))**3);parent=archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz');q=[{tuple(r['monomial']):gaussian_poly(B,r['coefficient'])for r in table}for table in parent['all_closed_conic_cover']['conics_monomial_coefficient_tables']]
    p={(int(m[0]),int(m[1]),3-sum(m)):decode_field(B,c)*E for m,c in disc['actual_homogeneous_main_P']};q.append(p);degrees=[2,2,3]
    def bareiss(raw):
        A=[row[:]for row in raw];n=len(A);previous=B.one;sgn=B.one;trace=[]
        for k in range(n-1):
            hit=next((j for j in range(k,n)if A[j][k]),None)
            if hit is None:return B.zero,trace
            if hit!=k:A[k],A[hit]=A[hit],A[k];sgn=-sgn
            pivot=A[k][k];trace.append([k,hit,encode_field(pivot)])
            for i in range(k+1,n):
                for j in range(k+1,n):
                    value=(A[i][j]*pivot-A[i][k]*A[k][j])/previous;field_bounds(value);assert value.den.degrees()[0]<=0,'nonpolynomial Bareiss division';A[i][j]=value
                A[i][k]=B.zero
            previous=pivot
        return sgn*A[-1][-1],trace
    mon=[tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),5)];M=[];nonreduced=[];labels=[]
    for index,m in enumerate(mon):
        choices=[i for i,d in enumerate(degrees)if m[i]>=d];assert choices
        if len(choices)>1:nonreduced.append(index)
        i=choices[0];shift=tuple(e-(degrees[i]if k==i else 0)for k,e in enumerate(m));row={tuple(a+b for a,b in zip(shift,e)):c for e,c in q[i].items()};M.append([row.get(e,B.zero)for e in mon]);labels.append([i,shift])
    for row in M:
        for c in row:field_bounds(c);assert c.den.degrees()[0]<=0
    full,fulltrace=bareiss(M);small,smalltrace=bareiss([[M[i][j]for j in nonreduced]for i in nonreduced]);assert full and small
    actual=full/small;expected=decode_field(B,disc['projective_main_P_resultant']['native'])*E**4
    assert actual==expected,('projective resultant mismatch',B.to_sympy(actual/expected))
    report={'status':'HI_ACTUAL21x21_MACAULAY_PROJECTIVE_MAIN_P_RESULTANT_EXACT','closed_discovery':disc,'clearing_scalar':encode_field(E),'all21_monomials':mon,'actual_source_row_labels':labels,'extraneous_row_column_indices':nonreduced,'full_Bareiss_trace':fulltrace,'extraneous_Bareiss_trace':smalltrace,'full_actual_determinant':encode_field(full),'extraneous_actual_determinant':encode_field(small),'projective_cleared_P_resultant':encode_field(actual),'exact_identity_full_equals_extraneous_times_expected_resultant':True,'all_intermediate_polynomial_degree100_and_40000bit_gates_checked':True}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    report=compute();out=ROOT/'work/first_I_hi_projective_resultant_matrix.json';assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n')
