"""Exact Gaussian polynomials over QQ using pairs of FLINT rational polynomials.

Division takes the polynomial parts of A*conj(B)/Norm(B) and checks the
remainder degree. Every exact division checks zero remainder. No modular
zero is used for division, gcd, factor support, or irreducibility.
"""
from flint import fmpq_poly,fmpq
import sympy as S
z=fmpq_poly();o=fmpq_poly([1]);GP0=(z,z);GP1=(o,z)
def nz(a):return bool(a[0])or bool(a[1])
def deg(a):return max(a[0].degree(),a[1].degree())
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def sub(a,b):return(a[0]-b[0],a[1]-b[1])
def norm(a):return a[0]*a[0]+a[1]*a[1]
def divrem(a,b):
 assert nz(b);d=norm(b);ar=a[0]*b[0]+a[1]*b[1];ai=a[1]*b[0]-a[0]*b[1];qr=divmod(ar,d)[0];qi=divmod(ai,d)[0];q=(qr,qi);r=sub(a,mul(b,q));assert not nz(r)or deg(r)<deg(b);return q,r
def exact(a,b):
 q,r=divrem(a,b);assert not nz(r);return q
def monic(a):
 if not nz(a):return a
 d=deg(a);ar,ai=a[0][d],a[1][d];nn=ar*ar+ai*ai;return((a[0]*ar+a[1]*ai)/nn,(a[1]*ar-a[0]*ai)/nn)
def gcd(a,b):
 while nz(b):a,b=b,divrem(a,b)[1]
 return monic(a)
def key(a):
 a=monic(a);return(str(a[0]),str(a[1]))
def enc(a):return{'real':list(map(str,a[0].coeffs())),'imag':list(map(str,a[1].coeffs()))}

def fromsym(poly):
 aa=[];bb=[]
 for c in reversed(poly.all_coeffs()):
  ar,ai=S.expand(c).as_real_imag();aa.append(fmpq(str(ar)));bb.append(fmpq(str(ai)))
 return monic((fmpq_poly(aa),fmpq_poly(bb)))

def reciprocal(a):
 d=deg(a);return monic((fmpq_poly([a[0][d-j]for j in range(d+1)]),fmpq_poly([a[1][d-j]for j in range(d+1)])))

def dec(record):return(fmpq_poly([fmpq(c)for c in record['real']]),fmpq_poly([fmpq(c)for c in record['imag']]))
def uni(pp):return fmpq_poly([pp.to_dict().get((j,),0)for j in range(max(0,int(pp.degrees()[0]))+1)])
