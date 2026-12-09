"""Cayley-Hamilton matrix inversion over characteristic-zero commutative algebras.

Intermediate entries may be zero divisors. Only the final determinant is
inverted, after the caller checks that its norm is a unit.
"""
def division_free_inverse_rows(rows,F,unit_callback):
 n=len(rows);assert all(len(row)==n for row in rows)
 eye=[[F(int(i==j))for j in range(n)]for i in range(n)];B=[r[:]for r in eye];penultimate=None
 for k in range(1,n+1):
  penultimate=B;AB=[[sum((rows[i][a]*B[a][j]for a in range(n)),F.zero)for j in range(n)]for i in range(n)];ck=-sum((AB[i][i]for i in range(n)),F.zero)/k
  B=[[AB[i][j]+(ck if i==j else F.zero)for j in range(n)]for i in range(n)]
 assert all(not c for row in B for c in row),'CayleyHamilton'
 determinant=(-1)**n*ck;nn=determinant.norm();unit_callback(nn)
 inv=[[(-c)/ck for c in row]for row in penultimate]
 assert all(sum((rows[i][a]*inv[a][j]for a in range(n)),F.zero)==eye[i][j]for i in range(n)for j in range(n))
 return inv,determinant
