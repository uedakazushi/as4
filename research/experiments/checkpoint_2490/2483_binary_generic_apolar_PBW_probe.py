"""GF discovery only: apolar exterior PBW in bases drawn from six certified points."""
import sys,json,gzip,runpy,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));p,im,em,rm,dm,tm=pd['embedding'];tp=3

def eb(c):
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,p)*pow(tp,int(m[0]),p)for m,a in poly.to_dict().items())%p
 return(ev(c.real)+im*ev(c.imag))*pow(ev(c.den),-1,p)%p
def eh(c):return(eb(c.a)+em*eb(c.b))%p
def ef(c):return(eh(c.a)+rm*eh(c.b))%p
wd=list(map(ef,ns['descended']));W=nmod_mat([wd[16*i:16*i+16]for i in range(16)],p)
def lb(co):
 def poly(terms):return sum(int(s.Rational(c).p)*pow(int(s.Rational(c).q),-1,p)*pow(tp,int(e),p)for e,c in terms)%p
 return(poly(co['real'])+im*poly(co['imag']))*pow(poly(co['den']),-1,p)%p
def e4(co):
 a,b,c,d=map(lb,co);return(a+em*b+rm*(c+em*d))%p
def e8(co):return(e4(co[:4])+dm*e4(co[4:]))%p
def e16(co):return(e8(co[0])+tm*e8(co[1]))%p
points=[[e16(co)for co in row]for row in pd['points']];records=[];tested=0
for subset in itertools.combinations(range(6),4):
 basis=[points[k]for k in subset]
 if nmod_mat(basis,p).rank()!=4:continue
 GG=nmod_mat([[basis[i//4][j//4]*basis[i%4][j%4]%p for j in range(16)]for i in range(16)],p);MM=GG*W;NN,nul=MM.transpose().nullspace();assert nul==10;relations=[[int(NN[k,j])for k in range(16)]for j in range(nul)]
 for order in itertools.permutations(range(4)):
  tested+=1;words=[(i,j)for i in order for j in order];RR,rank=nmod_mat([[row[4*i+j]for i,j in words]for row in relations],p).rref();assert rank==10;piv=[next(j for j in range(16)if RR[k,j])for k in range(rank)];lead={words[j]for j in piv};wanted={(order[i],order[j])for i in range(4)for j in range(i,4)}
  if lead!=wanted:continue
  normalcubes=[tuple(order[j]for j in reversed(ix))for ix in itertools.combinations(range(4),3)];images=[]
  for a,b,c in normalcubes:
   images.append([sum(basis[a][i]*basis[b][j]*basis[c][k]*wd[64*i+16*j+4*k+l]for i,j,k in itertools.product(range(4),repeat=3))%p for l in range(4)])
  cubicrank=nmod_mat(images,p).rank();rec={'basis_point_indices':subset,'order':order,'normal_cubic_images_rank':cubicrank,'exterior_PBW_degree3_verified':cubicrank==4};records.append(rec);print('GF_APOLAR_PBW_CANDIDATE',rec,flush=True)
report={'scope':'GF DISCOVERY ONLY; no generic or uniform PBW claim','prime':p,'parameter':3,'bases_from_six_points':True,'variable_orders_tested':tested,'candidates':records,'seconds':time.monotonic()-start};Path('work/2483_binary_generic_apolar_PBW_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('GF_APOLAR_PBW_SEARCH_DONE','TESTED',tested,'CANDIDATES',len(records),'SECONDS',time.monotonic()-start,flush=True)
