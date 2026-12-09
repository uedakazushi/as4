from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('nn=native_pfaffians')[0];exec(compile(prefix,'original_half_kernel','exec'))
import itertools
from flint import nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
rho=s.Symbol('rho');fam=json.loads(Path('work/3381_formIII_half_new_family.json').read_text());v=s.Matrix([s.sympify(c)for c in fam['v']]);C=s.zeros(12)
for co,(i,j)in zip(N.subs(ell,s.Rational(1,2))*v,PAIRS):C[i,j]=co;C[j,i]=-co
a,b,c,dd=Y;F=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+s.Rational(1,2)*a*c]],*[s.I*w for w in WEDGES]);W=F*C*F.T;X=s.Matrix([[s.sympify(c)for c in row]for row in fam['normalized_SS_to_wedge_graph']]);rel=F*s.eye(6).col_join(X);prime=17;im=4;point=0

def co(c):c=s.cancel(c.subs(rho,point));re,ii=s.expand_complex(c).as_real_imag();re=s.Rational(re);ii=s.Rational(ii);return(int(re.p)*pow(int(re.q),-1,prime)+im*int(ii.p)*pow(int(ii.q),-1,prime))%prime
wv=[co(c)for c in W];rr=[[co(rel[i,j])for j in range(6)]for i in range(16)]
def mat(rows,cols=None):return nmod_mat(rows,prime)if cols is None else nmod_mat(rows,cols,prime)
def rb(M):
 R,rank=M.rref();return nmod_mat([[int(R[i,j])for j in range(M.ncols())]for i in range(rank)],prime)if rank else nmod_mat(0,M.ncols(),prime)
def pivs(M):
 R,rank=M.rref();p=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  p.append(j);j+=1
 return p
coords={0:nmod_mat([[1]],prime)};words={0:[0]};dims=[1]
for n in range(1,5):
 flat=nmod_mat([[wv[i*4**(4-n)+j]for j in range(4**(4-n))]for i in range(4**n)],prime);rows=pivs(flat.transpose());B=nmod_mat([[int(flat[i,j])for j in range(flat.ncols())]for i in rows],prime);cols=pivs(B);minor=nmod_mat([[int(B[i,j])for j in cols]for i in range(len(rows))],prime);coords[n]=nmod_mat([[int(flat[i,j])for j in cols]for i in range(flat.nrows())],prime)*minor.inv();assert coords[n]*B==flat;words[n]=rows;dims.append(len(rows))
assert dims==[1,4,6,4,1]
ideals={}
for mask in range(16):
 ideals[mask]={0:nmod_mat(0,1,prime)}
 for n in range(1,5):
  ids=[4*w+k for w in words[n-1]for k in range(4)if mask>>k&1];M=nmod_mat([[int(coords[n][i,j])for j in range(dims[n])]for i in ids],prime)if ids else nmod_mat(0,dims[n],prime);ideals[mask][n]=rb(M)
valid={}
for mask in range(1,16):
 opts=[]
 for x in range(4):
  if not(mask>>x&1):continue
  smaller=mask^(1<<x);eqs=[];cdims=[]
  for n in range(4):
   J=ideals[smaller][n+1];ann,dim=J.nullspace();ann=nmod_mat([[int(ann[i,j])for j in range(dim)]for i in range(ann.nrows())],prime);mul=nmod_mat([[int(coords[n+1][4*w+x,j])for j in range(dims[n+1])]for w in words[n]],prime);E=mul*ann;eqs.append(E);cdims.append(dims[n]-E.rank())
  for target in range(1,16):
   if all(ideals[target][n].nrows()==cdims[n]and not any((ideals[target][n]*eqs[n]).entries())for n in range(4))and ideals[target][4].nrows()==1:opts.append((smaller,x,target))
 valid[mask]=opts
allowed=set(range(16))
while True:
 new={0}|{m for m in allowed if m and any(j in allowed and c in allowed for j,x,c in valid[m])}
 if new==allowed:break
 allowed=new
filtration={m:next(v for v in valid[m]if v[0]in allowed and v[2]in allowed)for m in allowed if m};print('COORDINATE_APOLAR_FILTRATION',15 in allowed,filtration,time.monotonic()-start,flush=True)
points=[]
for first in range(4):
 for tail in itertools.product(range(prime),repeat=3-first):
  p=(0,)*first+(1,)+tail;M=nmod_mat([[sum(p[i]*rr[4*i+j][k]for i in range(4))%prime for j in range(4)]for k in range(6)],prime);rank=M.rank()
  if rank<4:
   ker,dim=M.nullspace();q=[int(ker[j,0])for j in range(4)];nz=next(c for c in q if c);q=[c*pow(nz,-1,prime)%prime for c in q];points.append({'p':p,'q':q,'rank':rank})
print('GF_POINT_MODULE_POINTS',len(points),points,time.monotonic()-start,flush=True);rec={'status':'FINITE_GF_APOLAR_FILTRATION_AND_POINT_DISCOVERY_NOT_AS_PROOF','prime':prime,'i_embedding':im,'rho':point,'apolar_dimensions':dims,'coordinate_filtration_found':15 in allowed,'coordinate_filtration':filtration,'points':points,'seconds':time.monotonic()-start};Path('work/3389_half_apolar_GF_filtration.json').write_text(json.dumps(rec,indent=2,default=int)+'\n')
