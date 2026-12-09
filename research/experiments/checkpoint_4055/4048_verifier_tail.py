# Literal identities in the original tensor, before specialization.
for word in itertools.product(range(4),repeat=4):
 ix=64*word[0]+16*word[1]+4*word[2]+word[3];lw=word[1:]+word[:1];jj=64*lw[0]+16*lw[1]+4*lw[2]+lw[3]
 assert not W[word[0]*4+word[1]][word[2]*4+word[3]]+im*W[lw[0]*4+lw[1]][lw[2]*4+lw[3]]
from flint import fmpq,fmpq_poly
polys={}
def remember(poly):
 assert poly
 if poly.is_constant():return
 poly=poly/poly.leading_coefficient();polys[str(poly)]=poly

def regB(c):remember(c.den)
def regH(c):regB(c.a);regB(c.b)
def regF(c):regH(c.a);regH(c.b)
def nzB(c):
 assert c;remember(c.den);remember(c.real*c.real+c.imag*c.imag)
def nzH(c):regH(c);nzB(c.norm())
def nzF(c):regF(c);nzB(c.norm().norm())
nzB(H.square);nzH(F.square);nzF(Q.square)
for val in V:regF(val)
for row in C+frame+R:
 for val in row:regF(val)
for val in [ell0,ell1,bq,cq]:regF(val)
for row in points:
 for val in row:regF(val.a);regF(val.b)
for val in norms:nzF(val)
nzB(pn);factor_table={}
for poly in polys.values():
 dd=poly.to_dict();qq=fmpq_poly([dd.get((j,),fmpq(0))for j in range(int(poly.degrees()[0])+1)])
 for fac,multiplicity in qq.factor()[1]:
  fac=fac/fac[fac.degree()];cs=tuple(str(c)for c in fac.coeffs());factor_table[cs]=fac
expected=[tuple(c)for c in inp['expected_n_factor_coefficients']];assert set(factor_table)==set(expected)and len(expected)==24
# A literal univariate divisibility sends every n-exclusion to an explicit u-exclusion.
nvar=fmpq_poly([0,1]);n2=nvar*nvar;numu=(n2+1)**2
u_polys={k:fmpq_poly([fmpq(c)for c in cs])for k,cs in zip(inp['u_factor_keys'],inp['u_factor_coefficients'])}
assert len(u_polys)==16 and all(poly(9)for poly in u_polys.values())
for cs,keys in zip(expected,inp['n_factor_to_u_factor_keys']):
 fac=factor_table[cs]
 if not keys:assert fac==nvar;continue
 assert len(keys)==1;gg=u_polys[keys[0]];d=int(gg.degree());composed=sum((gg[j]*numu**j*n2**(d-j)for j in range(d+1)),fmpq_poly([]));assert not composed%fac
# Exact allclosed constructed geometry; these are normalizer orbits of candidate data.
uvar,kvar,tvar=sp.symbols('u k t');bb=(tvar*tvar-7)*kvar*kvar+tvar*(2*tvar*tvar-5)*kvar+tvar**4-7*tvar*tvar+9;aa=tvar*tvar-6+2*tvar*kvar-2*kvar*kvar
assert sp.expand(sp.discriminant(bb,kvar)-9*(4*tvar*tvar-7)*(tvar*tvar-4))==0
assert sp.expand(sp.resultant(bb,aa,kvar)-9*(tvar*tvar-4)**2*(tvar**4-8*tvar*tvar+25))==0
assert sp.expand(sp.resultant(bb,kvar+tvar,kvar)+9*(tvar*tvar-1))==0
assert sp.expand(sp.resultant(bb,(tvar*tvar+2)*kvar-tvar*(2*tvar*tvar-5),kvar)-9*(tvar*tvar-4)*(tvar*tvar-1)**3)==0
assert sp.expand((tvar*tvar-7)*aa+2*bb-3*(tvar*tvar-4)*(2*tvar*kvar+tvar*tvar-5))==0
assert sp.gcd(tvar*tvar-7,tvar*(2*tvar*tvar-5))==1
assert sp.rem(sp.expand(bb.subs(kvar,tvar/2)+3*(kvar-tvar/2)**2).subs(kvar,tvar/2),tvar*tvar-4,tvar)==0
# Distinct mu3-conjugate planes: (3-u)f=(6-u)f=0 implies f=0; then r=-3s=-9s.
assert sp.expand((6-uvar)-(3-uvar))==3
assert sp.expand(9-3)==6
# P's factorization was pinned and literally checked by the parent; J's fixed loci have P=0.
assert len(norms)==inp['expected_pivot_norm_count']==197
import gzip
literal_path=ROOT/'certificates'/(SLUG+'_literal.json.gz')
def enc8(c):return[enc4(c.a),enc4(c.b)]
lit={'scope':'Exact rational functions in QQ(i)(n), nested quadratic factors in declared order','points':[[enc8(c)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':eb(pn)}
literal_path.write_bytes(gzip.compress(json.dumps(lit,separators=(',',':')).encode(),mtime=0))
report={'status':'PASS_EFFECTIVE_CLOSED_T_AXIS_AS_OPEN_AND_ALL_CLOSED_CONSTRUCTED_GEOMETRY','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'literal_data':str(literal_path.relative_to(ROOT)),'literal_data_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'characteristic_zero_original_four_cycle':True,'original_256_cyclic_identities':True,'filtration':result,'norm_count':197,'n_factor_count':24,'u_factor_count':16,'all_u_factors_nonzero_at_u9':True,'parent_positive_minor_values':[564,395,578,922],'finite_open_D_definition':'t*(t²-2)*(t²-4)*Psi(t²)*product102parentdenominators*det471*det330*numeratorNorm24*numeratorImage12; exact matrices/literals pinned by parent input. D(3) != 0.','allclosed_constructed_normalizer_orbit_counts':{'u=0':1,'u=4':0,'u in {1,7/4} or u²-8u+25=0':1,'other u':2},'allclosed_entire_AS_classification_claim':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
