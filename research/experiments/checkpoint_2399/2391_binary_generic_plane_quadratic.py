"""Exact rowspace search for the two affine points on the nil-colon plane."""
from pathlib import Path
src=Path('work/2390_binary_generic_plane_point_minors.py').read_text();exec(compile(src[:src.index('wedge={')],'work/2390_quadratic_setup','exec'))
records=json.loads(gzip.decompress(Path('work/2390_binary_generic_plane_point_minors.json.gz').read_bytes()))
def dec8(cc):
 aa,bb,cc,dd,ee,ff,gg,hh=map(db,cc)
 fa=NativeQuadraticFraction(F,NativeQuadraticFraction(H,aa,bb),NativeQuadraticFraction(H,cc,dd));fb=NativeQuadraticFraction(F,NativeQuadraticFraction(H,ee,ff),NativeQuadraticFraction(H,gg,hh))
 return NativeQuadraticFraction(G,fa,fb)
polys=[{tuple(m):dec8(c)for m,c in q}for ix,q in records['minors']];mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));prime=1000000181;em=986098705;rm=296491852;dm=275681;im=int(s.sqrt_mod(-1,prime,all_roots=True)[0])
def sb(c):
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,prime)*pow(3,int(m[0]),prime)for m,a in poly.to_dict().items())%prime
 den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,prime)%prime
def sh(c):return(sb(c.a)+em*sb(c.b))%prime
def sf(c):return(sh(c.a)+rm*sh(c.b))%prime
def sample(c):return(sf(c.a)+dm*sf(c.b))%prime
E,rank=nmod_mat([[sample(q.get(m,G.zero))for m in mons]for q in polys],prime).transpose().rref();assert rank==11
selected=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];rows=[dict(polys[j])for j in selected];pivots=[]
def cost(c):return sum(len(poly.to_dict())for b in comps(c)for poly in [b.real,b.imag,b.den])
for k in range(rank):
 m=next(m for m in mons if any(q.get(m)for q in rows[k:]))
 i=min((j for j in range(k,rank)if rows[j].get(m)),key=lambda j:cost(rows[j][m]));rows[k],rows[i]=rows[i],rows[k]
 pivot=rows[k][m];inverse=G.one/pivot;rows[k]={mm:c*inverse for mm,c in rows[k].items()};pivots.append(m)
 for j in range(k+1,rank):
  factor=rows[j].get(m)
  if not factor:continue
  for mm,c in rows[k].items():
   v=rows[j].get(mm,G.zero)-factor*c
   if v:rows[j][mm]=v
   elif mm in rows[j]:del rows[j][mm]
 print('EXACT_PLANE_POINT_ROWSPACE_PIVOT',k,'MONOMIAL',m,'SECONDS',time.monotonic()-begin,flush=True)
line=next(q for q in rows if q.get((1,0))and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),G.zero)/line[(1,0)];ell1=-line.get((0,1),G.zero)/line[(1,0)]
quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)))
lead=quad[(0,2)];bq=(quad.get((0,1),G.zero)+quad.get((1,0),G.zero)*ell1)/lead;cq=(quad.get((0,0),G.zero)+quad.get((1,0),G.zero)*ell0)/lead
Q=NativeQuadraticFunctionField(G,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,G.zero)
yy=(-lq(bq)+Q.generator)/2;xx=lq(ell0)+lq(ell1)*yy
for i,q in enumerate(polys):
 answer=sum((lq(c)*xx**m[0]*yy**m[1]for m,c in q.items()),Q.zero);assert not answer,('OriginalPlaneMinorOnQuadratic',i)
 print('EXACT_ORIGINAL_POINT_MINOR_ON_AUX_QUADRATIC_PASS',i,'SECONDS',time.monotonic()-begin,flush=True)
def ep(poly):return[[int(m[0]),str(c)]for m,c in poly.to_dict().items()]
def eb(c):return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
def enc(c):return list(map(eb,comps(c)))
report={'status':'PASS','scope':'Exact original point(1,ell0+ell1*q,q,rho),q²+b*q+c=0 on mixednilcolonplane. Fourcycle andclosedKoszulfiltration stillpending.','ell0':enc(ell0),'ell1':enc(ell1),'b':enc(bq),'c':enc(cq),'selected_original_rows':selected,'pivots':[list(m)for m in pivots],'original_point_minors':15,'elapsed_seconds':time.monotonic()-begin}
out=Path('work/2391_binary_generic_plane_quadratic.json.gz');out.write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('PASS EXACT_GENERIC_BINARY_AUXILIARY_POINT_QUADRATIC','BYTES',out.stat().st_size,flush=True)
