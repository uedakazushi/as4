"""Characteristic-zero degree-four obstruction on the full K-deformation discriminant.

Only nonzero polynomial operations are inverted for the generic rank.
All original higher minors then vanish identically and specialize without
assuming the chosen generic pivots stay nonzero at closed points.
"""
from pathlib import Path
import json,time,functools,itertools,math,struct,subprocess,os,hashlib
import sympy as S
from flint import fmpq_poly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_univariate import GaussianUnivariateField,GaussianFraction
from first_I_K_deformation import build_K_deformation

def verify_discriminant_cover_identities():
 ctx=fmpq_mpoly_ctx.get(('u','Z'));u,Z=ctx.gens();a=(Z-2)**4;b=(Z-3)**2;D=a*(u+1)**2-64*u*b
 assert (2*a-64*b)**2-4*a*a==-256*(Z-3)**2*(Z-4)**2*(Z*Z-8)
 assert D.compose(u,ctx.constant(2))==-64*u
 assert D.compose(u,ctx.constant(4))==16*(u-1)**2
 assert a.gcd(2*a-64*b)==ctx.constant(1)
 return True

def build_discriminant_A4_source(root,path):
 st=time.monotonic();assert verify_discriminant_cover_identities();m=build_K_deformation(root)
 F,K,CC,X,Y,T=[m[n]for n in ['F','K','CC','X','Y','T']]
 oldF,oldK,oldCC=F,K,CC;oldX,oldY,oldT=X,Y,T;oldzero,oldone=oldF.zero,oldF.one;ii=oldF(oldK(S.I));L=[[]for _ in range(16)]
 for n,entries in enumerate([[(1,oldone/2),(4,oldone/2)],[(3,oldone/2),(12,oldone/2)],[(7,oldone/2),(13,oldone/2),(0,-oldone)],[(11,oldone/2),(14,oldone/2)],[(15,oldone),(2,-oldone/2),(8,-oldone/2)],[(5,oldone),(10,oldone),(0,oldX),(2,oldY/2),(8,oldY/2),(6,oldT/2),(9,oldT/2)]]):
  for at,co in entries:L[at].append((n,co))
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):L[4*a+b].append((n+6,ii));L[4*b+a].append((n+6,-ii))
 Rold=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(6)]for row in range(16)]
 ks=S.Symbol('k');B=GaussianMultivariateFunctionField(ks);G=IteratedQuadraticAlgebra(B,2);ep=G.generator;k=G(B(ks));zz=k+2/k;rad=G(B(S.I))*(k-2/k);uu=(32*(zz-3)**2-(zz-2)**4+8*(zz-3)*(zz-4)*rad)/(zz-2)**4
 assert(zz-2)**4*(uu+1)**2-64*uu*(zz-3)**2==G.zero
 @functools.cache
 def mono(u_exp,z_exp):return uu**u_exp*zz**z_exp
 @functools.cache
 def rational(co):return G(B(S.Rational(int(co.numerator),int(co.denominator))))
 def scale_leaf(v,shift):
  if not v:return G.zero
  de={int(ex[0])for ex in v.den.monoms()};assert len(de)==1;d=next(iter(de));den=sum((rational(co)*zz**int(ex[1])for ex,co in v.den.to_dict().items()),G.zero)
  def num(poly):
   out=G.zero
   for ex,co in poly.to_dict().items():
    hh=int(ex[0])+shift-d;assert hh%3==0;out+=rational(co)*mono(hh//3,int(ex[1]))
   return out
  return(num(v.real)+G(B(S.I))*num(v.imag))/den
 def convert(v,shift):return scale_leaf(v.a,shift)+ep*scale_leaf(v.b,shift)
 gw=[0,5,2,1];fw=[5,1,0,3,2,4];R=[]
 for row in range(16):
  a,b=divmod(row,4);R.append([convert(Rold[row][j],3-fw[j]-gw[a]-gw[b])for j in range(6)])
 assert uu==-((k-1-G(B(S.I)))/(k-1+G(B(S.I))))**4
 GG=GaussianUnivariateField(ks);mask=[0,1,0,1];cs=[1,1,0,1,0,0]
 def pol(q):
  out=fmpq_poly()
  for ex,co in q.to_dict().items():out[int(ex[0])]=co
  return out
 RR=[]
 for w in range(16):
  rr=[]
  for j in range(6):
   v=R[w][j]*ep**(mask[w//4]+mask[w%4]-cs[j]);assert not v.b
   a=v.a;rr.append(GaussianFraction(GG,pol(a.real),pol(a.imag),pol(a.den)))
  RR.append(rr)
 G=GG
 kg=GaussianFraction(G,pol(k.a.real),pol(k.a.imag),pol(k.a.den));ug=GaussianFraction(G,pol(uu.a.real),pol(uu.a.imag),pol(uu.a.den))
 M=[[G.one,G.zero,G.zero,G.zero],[G.zero,ug,ug,G.zero],[G.zero,-G(2)/kg,-kg,G.zero],[G.zero,G.zero,G.zero,G.one]]
 RR=[[sum((M[i][a]*RR[4*i+j][c]*M[j][b]for i in range(4)for j in range(4)),G.zero)for c in range(6)]for a in range(4)for b in range(4)]
 assert all(not RR[w][j]for w in [5,10]for j in range(6))
 
 def rref(m,n):
  rows=[r[:]for r in m];pivs=[];rank=0
  for pp in range(n):
   hit=next((j for j in range(rank,len(rows))if rows[j][pp]),None)
   if hit is None:continue
   rows[rank],rows[hit]=rows[hit],rows[rank];inv=G.one/rows[rank][pp];rows[rank]=[c*inv for c in rows[rank]]
   for j in range(len(rows)):
    if j!=rank and rows[j][pp]:
     c=rows[j][pp];rows[j]=[a-c*b for a,b in zip(rows[j],rows[rank])]
   pivs.append(pp);rank+=1
   if rank==len(rows):break
  return rows[:rank],pivs
 rels,relp=rref(list(map(list,zip(*RR))),16);assert len(relp)==6;R=list(map(list,zip(*rels)));
 # Clear all original Gaussian denominators per relation and primitive real gcd.
 prels=[]
 for row in rels:
  den=fmpq_poly([1])
  for v in row:den=den*(v.d//den.gcd(v.d))
  pairs=[(v.a*(den//v.d),v.b*(den//v.d))for v in row];common=fmpq_poly()
  for a,b in pairs:common=common.gcd(a).gcd(b)
  pairs=[(a//common,b//common)for a,b in pairs];dd=1
  for a,b in pairs:
   for poly in[a,b]:
    for c in poly.coeffs():dd=math.lcm(dd,int(c.denominator))
  prels.append([(a*dd,b*dd)for a,b in pairs])
 vecs=[]
 for rel in prels:
  for shift in [0,1,2]:
   for a in range(4):
    for b in range(4):
     v={}
     for ab,(re,im)in enumerate(rel):
      ix=(16*ab+4*a+b)if shift==0 else(64*a+4*ab+b)if shift==1 else(64*a+16*b+ab)
      if re:v[ix]=re
      if im:v[ix+256]=im
     vecs.append(v)
     vv={}
     for ix,c in v.items():vv[(ix+256)%512]=c if ix<256 else-c
     vecs.append(vv)
 path=Path(path)
 with path.open('wb')as out:
  w32=lambda v:out.write(struct.pack('<I',v));w64=lambda v:out.write(struct.pack('<Q',v));w32(0x41533453);w32(0);w32(len(vecs));w32(0)
  for j,v in enumerate(vecs):
   w32(j);w32(len(v))
   for ix,poly in v.items():
    w64(ix);assert all(c.denominator==1 for c in poly.coeffs());cs=[str(int(c))for c in poly.coeffs()];txt=(str(len(cs))+'  '+' '.join(cs)).encode();w32(len(txt));out.write(txt)
 assert len(vecs)==576
 return {'source_vectors':576,'real_coordinates':512,'complex_original_A4_relation_vectors':288,'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'seconds':time.monotonic()-st}

def verify_K_discriminant(root):
 root=Path(root);st=time.monotonic();work=root/'work'/'K_deformation_discriminant_exact';work.mkdir(exist_ok=True)
 inp=work/'source.bin';source=build_discriminant_A4_source(root,inp)
 include=Path(os.environ.get('AS4_FLINT_INCLUDE','/workspace/as4-tools/flint-deps/root/usr/include'))
 library=Path(os.environ.get('AS4_FLINT_LIBRARY','/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0'))
 assert include.is_dir() and library.is_file(),'FLINT headers/library required; provide AS4_FLINT_INCLUDE/AS4_FLINT_LIBRARY'
 binary=work/'rank';command=[os.environ.get('CXX','g++'),'-std=c++17','-O2','-fopenmp','-I'+str(include),str(root/'code/exact_univariate_polynomial_module_rank.cpp'),str(library),'-lgmp','-Wl,-rpath,'+str(library.parent),'-o',str(binary)]
 result=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60);(work/'compile.txt').write_text(result.stdout);assert result.returncode==0,result.stdout
 output=work/'rank_result'
 with (work/'rank.txt').open('w')as log:result=subprocess.run([str(binary),str(inp),str(output),'600'],stdout=log,stderr=subprocess.STDOUT,timeout=660)
 assert result.returncode==0
 profile=json.loads(Path(str(output)+'_rank_profile.json').read_text())
 assert profile['pivots']==438 and profile['remaining_nonzero_source_columns']==0 and profile['remaining_source_entries']==0 and not profile['partial_pivot'],profile
 return {'status':'PASS_K_DEFORMATION_ALL_CLOSED_DISCRIMINANT_EXCLUSION_BY_EXACT_A4_DIMENSION_37','source':source,'exact_QQ_k_realified_rank':438,'exact_QQi_k_rank':219,'generic_A4_dimension':37,'all_closed_A4_dimension_at_least':37,'all_closed_non_AS_on_D_model_zero':True,'generic_pivot_units_at_closed_points_assumed':False,'finite_field_zeros_used_for_upper_rank':False,'rank_profile':profile,'rank_transcript_sha256':hashlib.sha256(Path(str(output)+'_pivots.txt').read_bytes()).hexdigest(),'full_AS4_complete':False,'seconds':time.monotonic()-st}
