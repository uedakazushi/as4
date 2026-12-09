// Scalar Bareiss determinant in Z[k]/(k^2+2k-1), for the n-trace grid verifier.
#include <gmpxx.h>
#include <algorithm>
#include <cstring>
#include <vector>

struct Pair {
    mpz_class x, y;
};

static void multiply(Pair& out, const Pair& a, const Pair& b, mpz_class& temp) {
    // (x+y*k)(u+v*k)=(xu+yv)+(xv+yu-2yv)*k.
    mpz_mul(temp.get_mpz_t(), a.y.get_mpz_t(), b.y.get_mpz_t());
    mpz_mul(out.x.get_mpz_t(), a.x.get_mpz_t(), b.x.get_mpz_t());
    mpz_add(out.x.get_mpz_t(), out.x.get_mpz_t(), temp.get_mpz_t());
    mpz_mul(out.y.get_mpz_t(), a.x.get_mpz_t(), b.y.get_mpz_t());
    mpz_addmul(out.y.get_mpz_t(), a.y.get_mpz_t(), b.x.get_mpz_t());
    mpz_mul_2exp(temp.get_mpz_t(), temp.get_mpz_t(), 1);
    mpz_sub(out.y.get_mpz_t(), out.y.get_mpz_t(), temp.get_mpz_t());
}

extern "C" int det2(int n, const char** entries, char* low, char* high, int size) {
    std::vector<Pair> mat(n*n);
    for (int i=0; i<n*n; ++i) {
        mat[i].x.set_str(entries[2*i], 10);
        mat[i].y.set_str(entries[2*i+1], 10);
    }

    Pair previous, conjugate, left, right, delta, numerator;
    mpz_class temp, norm;
    previous.x=1;
    int sign=1;
    for (int k=0; k<n-1; ++k) {
        int pivot=k;
        while (pivot<n && mat[pivot*n+k].x==0 && mat[pivot*n+k].y==0) ++pivot;
        if (pivot==n) {
            std::strcpy(low,"0");
            std::strcpy(high,"0");
            return 0;
        }
        if (pivot!=k) {
            for (int j=k; j<n; ++j) std::swap(mat[pivot*n+j],mat[k*n+j]);
            sign=-sign;
        }
        conjugate.x=previous.x-2*previous.y;
        conjugate.y=-previous.y;
        norm=previous.x*conjugate.x+previous.y*conjugate.y;
        for (int i=k+1; i<n; ++i) {
            for (int j=k+1; j<n; ++j) {
                multiply(left,mat[k*n+k],mat[i*n+j],temp);
                multiply(right,mat[i*n+k],mat[k*n+j],temp);
                delta.x=left.x-right.x;
                delta.y=left.y-right.y;
                // The determinantal identity makes division by the previous minor exact.
                multiply(numerator,delta,conjugate,temp);
                mpz_divexact(mat[i*n+j].x.get_mpz_t(),numerator.x.get_mpz_t(),norm.get_mpz_t());
                mpz_divexact(mat[i*n+j].y.get_mpz_t(),numerator.y.get_mpz_t(),norm.get_mpz_t());
            }
        }
        previous=mat[k*n+k];
    }

    Pair& value=mat[n*n-1];
    if (sign<0) {
        value.x=-value.x;
        value.y=-value.y;
    }
    if (mpz_sizeinbase(value.x.get_mpz_t(),10)+3>=static_cast<size_t>(size)
        || mpz_sizeinbase(value.y.get_mpz_t(),10)+3>=static_cast<size_t>(size)) return 1;
    mpz_get_str(low,10,value.x.get_mpz_t());
    mpz_get_str(high,10,value.y.get_mpz_t());
    return 0;
}
