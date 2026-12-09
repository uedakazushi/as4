"""Finite-only feasibility of the two nil-parent pairings,no char0 inference."""
import json
from flint import fmpq
from first_I_diagonal_quadratic_mixed_tensor import construct
from first_I_diagonal_bounded_gaussian import Element as BaseElement
from first_I_diagonal_quadratic_mixed_basis import Element
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction,NativeQuadraticFunctionField
from first_I_mixed_quartic_finite_norm import Finite
from first_I_reflected_regular_points import ROOT,archive

B,E,h,t,S,U,n,ii,v,C,W,R,P,source=construct();Q=NativeQuadraticFunctionField(E,E(t*t-4));lift=lambda c:NativeQuadraticFraction(Q,E(c),E.zero);one,zero=Q.one,Q.zero;H,T,N=lift(E(h)),lift(E(t)),lift(n);R=[[lift(c)for c in row]for row in R];xi=Q.generator;up=[zero,one,(-T+xi)/2,zero];um=[c.conjugate()for c in up];eu=[one,zero,H-N,(T+xi)/(2*H)];em=[c.conjugate()for c in eu]
def base(c):
    p=lambda q:B.context.from_dict({tuple(m):fmpq(v)for m,v in q});return BaseElement(B,GaussianMultivariateFraction(B.native,p(c['real']),p(c['imag']),p(c['den'])))
def dec(c):return NativeQuadraticFraction(Q,Element(E,[base(x)for x in c[0]]),Element(E,[base(x)for x in c[1]]))
old=json.loads((ROOT/'work/first_I_diagonal_quadratic_direct_kernel_witnesses_report.json').read_text());mat=[[dec(c)for c in row]for row in old['canonical_quotient']];ann=[[dec(c)for c in row]for row in old['ann']];out=[]
for hv,tv,imag in[(2,3,469),(2,3,540),(3,3,469),(469,3,469)]:
    try:
        ff=Finite(E,hv,tv,1009,imag);m=[[ff.element(c)for c in row]for row in mat];aa=[[ff.element(c)for c in row]for row in ann];RR=[[ff.element(c)for c in row]for row in R];vv=[[ff.element(c)for c in row]for row in[up,eu,um,em]]
        def total(xs):
            z=ff.zero
            for x in xs:z=ff.add(z,x)
            return z
        def sub(a,b):return ff.add(a,ff.neg(b))
        lam=[sub(ff.mul(m[1][2],m[2][3]),ff.mul(m[2][2],m[1][3])),sub(ff.mul(m[2][2],m[0][3]),ff.mul(m[0][2],m[2][3])),sub(ff.mul(m[0][2],m[1][3]),ff.mul(m[1][2],m[0][3]))];q=[total(ff.mul(lam[i],aa[i][j])for i in range(3))for j in range(6)];qm=[c[:4]+tuple(-x%ff.p for x in c[4:])for c in q];L=[[[total(ff.mul(z[k],RR[k][4*a+b])for k in range(6))for b in range(4)]for a in range(4)]for z in[q,qm]]
        def pairing(M,x,y):return total(ff.mul(ff.mul(x[a],M[a][b]),y[b])for a in range(4)for b in range(4))
        As=[[[pairing(M,x,y)for y in right]for x in left]for M,left,right in[(L[0],vv[:2],vv[2:]),(L[1],vv[2:],vv[:2])]];A,D=As;dets=[ff.norm(sub(ff.mul(X[0][0],X[1][1]),ff.mul(X[0][1],X[1][0])))for X in As];trace=total([ff.neg(ff.mul(D[1][1],A[0][0])),ff.mul(D[1][0],A[1][0]),ff.mul(D[0][1],A[0][1]),ff.neg(ff.mul(D[0][0],A[1][1]))]);leftzero=all(total(ff.mul(x[a],L[0][a][b])for a in range(4))==ff.zero for x in vv[2:]for b in range(4));out.append({'h':hv,'t':tv,'i':imag,'pairing_norms':dets,'left_opposite_parent_kernel_zero':leftzero,'trace_zero':trace==ff.zero,'trace':trace});print('FINITE_TWO_PAIRING_GUIDE',out[-1],flush=True)
    except AssertionError as e:out.append({'h':hv,'t':tv,'i':imag,'improper_or_failed':repr(e)})
(ROOT/'work/first_I_diagonal_quadratic_finite_pairing_guide.json').write_text(json.dumps({'status':'FINITE_ONLY_PAIRING_GUIDE','points':out},indent=2)+'\n')
