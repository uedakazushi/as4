from pathlib import Path
import json,sys,itertools,time,math
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
build_double_cubic_point_model=lambda root:import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model(root,-1,-1)
from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();m=build_double_cubic_point_model('.');lit=json.load(open('work/5831_minusone_tau2_six_candidate_RUR.json'));mod=fmpq_poly([1,0,0,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);o=fmpq_poly([1]);xi=fmpq_poly([0,1]);ii=xi*xi;T=(xi-xi**3)%mod;assert T*T%mod==2*o and ii*ii%mod==-o;reports=[]
def rref(a,n):
 a=[row[:]for row in a];rank=0;piv=[]
 for j in range(n):
  hit=next((i for i in range(rank,len(a))if a[i][j]),None)
  if hit is None:continue
  a[rank],a[hit]=a[hit],a[rank];iv=nf.iv(a[rank][j]);a[rank]=[c*iv%mod for c in a[rank]]
  for i in range(len(a)):
   if i!=rank and a[i][j]:
    c=a[i][j];a[i]=[(v-c*w)%mod for v,w in zip(a[i],a[rank])]
  piv.append(j);rank+=1
  if rank==len(a):break
 return a[:rank],piv
for sign in [1,-1]:
 begin=time.monotonic();kappa=(-fmpq('-2')*o+sign*fmpq('2')*ii)/(2*fmpq('1'));Z=[]
 for cs in lit['top12_polynomials']:
  v=z
  for c in reversed(cs):v=(v*kappa+fmpq(c))%mod
  Z.append(v)
 V=[v*T**b%mod for v,b in zip(Z,m['weights'])]
 def ev(p):
  out=z
  for ex,c in p.to_dict().items():
   v=fmpq_poly([c])*T**int(ex[12])%mod
   for a,e in zip(V,ex[:12]):
    if e:v=v*a**int(e)%mod
   out=(out+v)%mod
  return out
 C=[[ev(p)for p in row]for row in m['C']];P=ev(m['P']);assert P and all(not ev(q)for q in m['Q']);assert all(not ev(p)for p in m['sources'][1170:]);frame=[[z]*12 for i in range(16)]
 for j,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,-o),(2,-o/2),(8,-o/2),(6,T/2),(9,T/2)]]):
  for at,c in entries:frame[at][j]=c
 for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
 rels=[[sum((frame[w][j]*C[j][col]for j in range(12)),z)%mod for w in range(16)]for col in range(6)];rels,pivs=rref(rels,16);assert len(pivs)==6
 for row in rels:
  den=math.lcm(*(int(c.denominator)for p in row for c in p.coeffs()));g=math.gcd(*(abs(int(c*den))for p in row for c in p.coeffs()));scale=fmpq(den,g)
  for j in range(16):row[j]*=scale
 report={'kappa_sign':sign,'kappa_coefficients':list(map(str,kappa.coeffs())),'top12_original_V':[list(map(str,p.coeffs()))for p in V],'original_P':list(map(str,P.coeffs())),'relations':[[list(map(str,p.coeffs()))for p in row]for row in rels],'dimensions':{}}
 for degree in [3,4]:
  btime=time.monotonic();dim=4**degree;nrows=6*(degree-1)*4**(degree-2);A=fmpq_mat(4*nrows,4*dim);k=0
  for rel in rels:
   for shift in range(degree-1):
    for before in itertools.product(range(4),repeat=shift):
     for after in itertools.product(range(4),repeat=degree-2-shift):
      vec={}
      for ab,c in enumerate(rel):
       if c:
        ix=0
        for a in before+divmod(ab,4)+after:ix=4*ix+a
        vec[ix]=c
      for e in range(4):
       for ix,c in vec.items():
        v=c*xi**e%mod
        for j,co in enumerate(v.coeffs()):A[4*k+e,4*ix+j]=co
      k+=1
  assert k==nrows;rank=A.rank();assert rank%4==0;hh=dim-rank//4;report['dimensions'][str(degree)]=hh;print('EXACT_DOUBLE_TAU2_EXTRA_GROWTH',sign,degree,hh,'QQrank',rank,'seconds',time.monotonic()-btime,flush=True)
 report['seconds']=time.monotonic()-begin;reports.append(report)
status='PASS_BOTH_EXTRA_TAU2_CANDIDATES_NON_AS_A4_37'if all(r['dimensions']=={'3':20,'4':37}for r in reports)else'EXACT_GROWTH_REQUIRES_FURTHER_ANALYSIS';out={'status':status,'field_modulus':list(map(str,mod.coeffs())),'fixed_Nakayama_sign_plus_i':True,'two_kappa_roots_checked_separately':True,'all495_original8Pfaffians_checked':True,'candidates':reports,'seconds':time.monotonic()-st};Path('work/5832_minusone_tau2_extra_two_growth.json').write_text(json.dumps(out,indent=2)+'\n');print(status,out['seconds'],flush=True)
