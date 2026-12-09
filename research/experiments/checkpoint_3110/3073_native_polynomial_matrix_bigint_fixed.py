"""Research-only FLINT 3.6.0 polynomial-matrix bridge; outputs rechecked in python-flint.

Struct layout checked against upstream v3.6.0 src/fmpz_types.h. No native
pointer from a Python polynomial is used. Values cross the API as integer text.
"""
import sys
# Only trusted exact polynomial coefficients are parsed in this research process.
sys.set_int_max_str_digits(0)
import ctypes as C
from pathlib import Path
import flint
from flint import fmpz_poly
assert flint.__FLINT_VERSION__=='3.6.0'
class Poly(C.Structure):
 _fields_=[('coeffs',C.c_void_p),('alloc',C.c_long),('length',C.c_long)]
class Mat(C.Structure):
 _fields_=[('entries',C.POINTER(Poly)),('r',C.c_long),('c',C.c_long),('stride',C.c_long)]
libpath=next((Path(flint.__file__).parent.parent/'python_flint.libs').glob('libflint-*.so.*'));lib=C.CDLL(str(libpath))
lib.fmpz_poly_mat_init.argtypes=[C.POINTER(Mat),C.c_long,C.c_long];lib.fmpz_poly_mat_init.restype=None
lib.fmpz_poly_mat_clear.argtypes=[C.POINTER(Mat)];lib.fmpz_poly_mat_clear.restype=None
lib.fmpz_poly_set_str.argtypes=[C.POINTER(Poly),C.c_char_p];lib.fmpz_poly_set_str.restype=C.c_int
lib.fmpz_poly_get_str.argtypes=[C.POINTER(Poly)];lib.fmpz_poly_get_str.restype=C.c_void_p
lib.fmpz_poly_clear.argtypes=[C.POINTER(Poly)];lib.fmpz_poly_clear.restype=None
lib.flint_free.argtypes=[C.c_void_p];lib.flint_free.restype=None
for name in ['fmpz_poly_mat_solve','fmpz_poly_mat_solve_fflu']:
 fn=getattr(lib,name);fn.argtypes=[C.POINTER(Mat),C.POINTER(Poly),C.POINTER(Mat),C.POINTER(Mat)];fn.restype=C.c_int

def _entry(a,i,j):return C.byref(a.entries[i*a.stride+j])
def _put(ptr,p):
 coeffs=p.coeffs();data=(str(len(coeffs))+'  '+' '.join(str(int(c))for c in coeffs)).encode();assert lib.fmpz_poly_set_str(ptr,data)==0

def _get(ptr):
 raw=lib.fmpz_poly_get_str(ptr);assert raw
 try:
  fields=C.string_at(raw).decode().split();n=int(fields[0]);assert len(fields)==n+1;return fmpz_poly([int(c)for c in fields[1:]])
 finally:lib.flint_free(raw)

def solve(A,B,method='solve',verify=True):
 n=len(A);k=len(B[0]);assert n and len(B)==n and all(len(r)==n for r in A)and all(len(r)==k for r in B);a=Mat();b=Mat();x=Mat();den=Poly()
 lib.fmpz_poly_mat_init(C.byref(a),n,n);lib.fmpz_poly_mat_init(C.byref(b),n,k);lib.fmpz_poly_mat_init(C.byref(x),n,k)
 try:
  assert a.r==a.c==a.stride==n and b.r==n and b.c==b.stride==k
  for i in range(n):
   for j in range(n):_put(_entry(a,i,j),A[i][j])
   for j in range(k):_put(_entry(b,i,j),B[i][j])
  ok=getattr(lib,'fmpz_poly_mat_'+method)(C.byref(x),C.byref(den),C.byref(a),C.byref(b))
  if not ok:raise ArithmeticError('Singular polynomial matrix')
  D=_get(C.byref(den));assert D;X=[[_get(_entry(x,i,j))for j in range(k)]for i in range(n)]
  if verify:
   for i in range(n):
    for j in range(k):assert sum((A[i][h]*X[h][j]for h in range(n)),fmpz_poly([]))==D*B[i][j]
  return X,D
 finally:
  lib.fmpz_poly_mat_clear(C.byref(x));lib.fmpz_poly_mat_clear(C.byref(b));lib.fmpz_poly_mat_clear(C.byref(a));lib.fmpz_poly_clear(C.byref(den))
if __name__=='__main__':
 x=fmpz_poly([0,1]);A=[[x+1,fmpz_poly([2])],[fmpz_poly([3]),x-1]];B=[[x],[fmpz_poly([1])]]
 for method in ['solve','solve_fflu']:
  X,D=solve(A,B,method);print('NATIVE_POLY_MATRIX_SMOKE_PASS',method,str(D),flush=True)
 try:solve([[x,2*x],[fmpz_poly([1]),fmpz_poly([2])]],B)
 except ArithmeticError:print('NATIVE_POLY_MATRIX_SINGULAR_HANDLED_PASS',flush=True)
 else:raise AssertionError('Expected singular solve')
