"""Fraction-free positive row normalization with the existing small gates."""
import time
from flint import fmpz_poly,fmpz_mat


def normalize(A,start):
    n=len(A);width=len(A[0]);assert n<=40 and width+n<=300;Z=fmpz_poly([]);O=fmpz_poly([1]);raw=[row[:n]for row in A];M=[row[:]+[O if i==j else Z for j in range(n)]for i,row in enumerate(raw)];previous=O;sign=1;divisions=0
    def bound(p):
        assert time.monotonic()-start<120,'fractionfree inverse120seconds';assert p.degree()<=24000;assert all(abs(int(c)).bit_length()<=40000 for c in p.coeffs());return p
    for k in range(n-1):
        hits=[i for i in range(k,n)if M[i][k]];assert hits;at=min(hits,key=lambda i:M[i][k].degree())
        if at!=k:M[k],M[at]=M[at],M[k];sign=-sign
        pivot=M[k][k]
        for i in range(k+1,n):
            for j in range(k+1,2*n):
                value=pivot*M[i][j]-M[i][k]*M[k][j];q=bound(value//previous);assert q*previous==value;M[i][j]=q;divisions+=1
            M[i][k]=Z
        previous=pivot
    denominator=M[-1][n-1];assert denominator;inverse=[[Z]*n for _ in range(n)]
    for i in reversed(range(n)):
        for j in range(n):
            value=denominator*M[i][n+j]-sum((M[i][k]*inverse[k][j]for k in range(i+1,n)),Z);q=bound(value//M[i][i]);assert q*M[i][i]==value;inverse[i][j]=q;divisions+=1
    assert all(sum((inverse[i][k]*raw[k][j]for k in range(n)),Z)==denominator*int(i==j)for i in range(n)for j in range(n))
    output=[[bound(sum((inverse[i][k]*A[k][j]for k in range(n)),Z))for j in range(width)]for i in range(n)];assert all(output[i][j]==denominator*int(i==j)for i in range(n)for j in range(n));sanity=[]
    for at in[1,3,5]:
        det=fmpz_mat([[int(c(at))for c in row]for row in raw]).det();assert denominator(at)==sign*det;sanity.append({'parameter':at,'determinant':str(det)})
    records=[]
    for row,change in zip(output,inverse):
        common=denominator
        for c in row+change:common=common.gcd(c)
        d=denominator//common;rr=[c//common for c in row];ww=[c//common for c in change]
        if d.leading_coefficient()<0:d=-d;rr=[-c for c in rr];ww=[-c for c in ww]
        assert all(rr[j]==sum((ww[k]*A[k][j]for k in range(n)),Z)for j in range(width));records.append({'row_denominator':list(map(int,d.coeffs())),'integer_row':[list(map(int,c.coeffs()))for c in rr],'integer_change':[list(map(int,c.coeffs()))for c in ww]})
    return records,{'method':'integerpolynomialBareiss inverse;primitivepositiveadjugaterows','exact_polynomial_divisions':divisions,'three_independent_integer_determinants':sanity,'raw_pivot_determinant_up_to_sign':list(map(int,denominator.coeffs())),'all_inverse_and_original_positive_row_products_exact':True}
