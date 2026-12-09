"""Exact generic mixed nil-colon plane, with original relation image."""
import sys,runpy,json,itertools,time,gzip
from pathlib import Path
sys.path.insert(0,'code')
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import nmod_mat
B,H,F=ns['B'],ns['H'],ns['F'];t=ns['t'];s=ns['s'];f=ns['f'];start=time.monotonic()
R=[[ns['descended'][16*i+j]for j in range(6)]for i in range(16)]
def components(c):return[c.a.a,c.a.b,c.b.a,c.b.b]
scales=[]
for j in range(6):
 den=B.polynomial_one
 for row in R:
  for c in components(row[j]):den=den*(c.den//den.gcd(c.den))
 common=B.polynomial_zero
 for row in R:
  for c in components(row[j]):
   common=common.gcd(c.real*(den//c.den));common=common.gcd(c.imag*(den//c.den))
 assert common
 scale=GaussianMultivariateFraction(B,den,B.polynomial_zero,common)
 for i in range(16):R[i][j]=R[i][j]*F(scale)
 scales.append(scale)
print('PRIMITIVE_ORIGINAL_RELATION_COLUMNS_READY','MAXDEG',max(max((int(m[0])for q in components(c)for poly in [q.real,q.imag,q.den]for m in poly.to_dict()),default=0)for row in R for c in row),'SECONDS',time.monotonic()-start,flush=True)
G=NativeQuadraticFunctionField(F,F(B(t*t-4)))
def lift(c):return NativeQuadraticFraction(G,c,F.zero)
zeta=(-G(B(t))+G.generator)/2;zetabar=zeta.conjugate();u=[G.zero,G.one,lift(f)*zeta,G.zero];v=[G.zero,G.one,lift(f)*zetabar,G.zero]
RR=[[lift(c)for c in row]for row in R]
A=[[sum((RR[4*i+j][k]*u[j]for j in range(4)),G.zero)for k in range(6)]for i in range(4)]
BB=[[sum((RR[4*i+j][k]*v[i]for i in range(4)),G.zero)for k in range(6)]for j in range(4)]
prime=1000000181;em=986098705;rm=296491852;dm=275681;im=int(s.sqrt_mod(-1,prime,all_roots=True)[0])
def sb(c):
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(3,int(m[0]),prime)for m,a in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
def sh(c):return(sb(c.a)+em*sb(c.b))%prime
def sf(c):return(sh(c.a)+rm*sh(c.b))%prime
def sample(c):return(sf(c.a)+dm*sf(c.b))%prime
def piv(rows):
 E,rank=nmod_mat(rows,prime).rref();return[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)]
sampled=[[sample(c)for c in row]for row in A];rows=piv(list(map(list,zip(*sampled))));assert len(rows)==3;cols=piv([sampled[j]for j in rows]);assert len(cols)==3
def det(cc):
 out=G.zero
 for perm in itertools.permutations(range(3)):
  term=G((-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3)))
  for i,j in enumerate(perm):term*=A[rows[i]][cc[j]]
  out+=term
 return out
null=[];pivot=det(cols);assert sample(pivot)
for free in [j for j in range(6)if j not in cols]:
 cc=cols+[free];vv=[G.zero]*6
 for k,j in enumerate(cc):vv[j]=det(cc[:k]+cc[k+1:])*(-1 if k%2 else 1)
 assert all(not sum((a*b for a,b in zip(row,vv)),G.zero)for row in A)
 null.append(vv)
print('ORIGINAL_NIL_POINT_RANK3_KERNEL_EXACT_PASS','SECONDS',time.monotonic()-start,flush=True)
residual=[[sum((a*b for a,b in zip(row,vv)),G.zero)for vv in null]for row in BB]
assert all(not c for row in residual[1:3]for c in row)
k=next(j for j,c in enumerate(residual[3])if c);rho=-residual[0][k]/residual[3][k]
assert all(not(a+rho*b)for a,b in zip(residual[0],residual[3]));assert sample(rho)==692581039
print('EXACT_GENERIC_MIXED_NIL_COLON_PLANE_PASS','RHO_GF',sample(rho),'SECONDS',time.monotonic()-start,flush=True)
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def ef(c):return list(map(eb,components(c)))
report={'status':'PASS','scope':'Generic original E1u+ has rank3; left multiplication u- modulo E1u+ has rank1 and kernelplane d=rho*a. This is not yet an AS/Koszul closed-parameter proof.','parameter':'t','tower':'eta²=(t²-4)(4t²-7),r²=S,delta²=t²-4','rho':[ef(rho.a),ef(rho.b)],'primitive_relation_image':[[ef(c)for c in row]for row in R],'column_scales':[eb(c)for c in scales],'selected_rows':rows,'selected_columns':cols,'elapsed_seconds':time.monotonic()-start}
Path('work/2388_binary_generic_nil_colon_plane.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS GENERIC_NIL_COLON_PLANE_NOT_YET_POINT_CYCLE',flush=True)
