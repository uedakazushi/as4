#include <cstdio>
#include <cstdlib>
#include <flint/fmpz_poly_mat.h>

// Bounded caller supplies one square ZZ[k] system, then independently
// replays every original row. Input/output use FLINT's integer format.
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    FILE *in = fopen(argv[1], "r"), *out = fopen(argv[2], "w");
    long n;
    if (!in || !out || fscanf(in, "%ld", &n) != 1 || n < 1 || n > 40) return 3;
    fmpz_poly_mat_t A, B, X;
    fmpz_poly_t den;
    fmpz_poly_mat_init(A, n, n); fmpz_poly_mat_init(B, n, 1);
    fmpz_poly_mat_init(X, n, 1); fmpz_poly_init(den);
    for (long i=0; i<n; ++i) for (long j=0; j<n; ++j)
        if (!fmpz_poly_fread(in, fmpz_poly_mat_entry(A,i,j))) return 4;
    for (long i=0; i<n; ++i)
        if (!fmpz_poly_fread(in, fmpz_poly_mat_entry(B,i,0))) return 5;
    fclose(in);
    int ok = fmpz_poly_mat_solve(X, den, A, B);
    fprintf(out, "%d\n", ok);
    if (ok) {
        fmpz_poly_fprint(out, den); fputc('\n',out);
        for (long i=0; i<n; ++i) {
            fmpz_poly_fprint(out, fmpz_poly_mat_entry(X,i,0)); fputc('\n',out);
        }
    }
    fclose(out);
    fmpz_poly_mat_clear(A); fmpz_poly_mat_clear(B); fmpz_poly_mat_clear(X); fmpz_poly_clear(den);
    return ok ? 0 : 6;
}
