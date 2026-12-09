"""All AS4 objects on Q=b²+c²: one class, with an exact eleven-ideal filtration."""
import json,hashlib,itertools
from pathlib import Path
import sympy as s
from flint import nmod_mat
import verify_scalar_quarter_two_point_balanced_nondeg_binary_zero_candidates as candidate
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];K=candidate.K;tk=K.from_sympy(K.ext.as_expr());assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(5)+s.sqrt(7)))==0
path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json';witness=json.loads(path.read_text());assert list(map(str,K.mod.to_list()))==list(map(str,witness['base_minpoly']))
def base_decode(coeff):
 value=K.zero
 for co in coeff:value=value*tk+K.convert(s.Rational(co))
 return value
D=base_decode(witness['field_D']);h=K.from_sympy(s.sqrt(7));k=K.from_sympy(s.I*s.sqrt(5));assert D==(7-4*h)*(5+2*k)/3 and D
class BaseAdapter:
 zero=K.zero;one=K.one
 def __call__(self,value):
  if isinstance(value,type(K.one)):return value
  try:return K.convert(value)
  except Exception:return K.from_sympy(s.sympify(value))
F=NativeQuadraticFunctionField(BaseAdapter(),D)
def decode(co):return F(base_decode(co['a']))+F(base_decode(co['b']))*F.generator
points=[[decode(co)for co in row]for row in witness['points']];spaces={int(j):[[decode(co)for co in row]for row in rows]for j,rows in witness['subspaces'].items()};table={int(j):tuple(edge)for j,edge in witness['filtration'].items()}
b=(5+k-h*(1+k))/2;c=(-41+20*h+(4-h)*k)/12;q=(-F(b)+F.generator)/2;rho=(h-1)*(1+k)/6;ell0=(k-h)/3;ell1=(h+1)*(k-1)/6
assert F(q*q+F(b)*q+F(c))==F.zero;assert points[2]==[F.one,F(ell0)+F(ell1)*q,q,F(rho)]
prime,theta_mod,sqrtD_mod=witness['pivot_embedding']
def modbase(co):
 out=0
 for cq in co.to_list():out=(out*theta_mod+int(cq.numerator)*pow(int(cq.denominator)%prime,-1,prime))%prime
 return out
assert sqrtD_mod*sqrtD_mod%prime==modbase(D)
def sample(co):return(modbase(co.a)+sqrtD_mod*modbase(co.b))%prime
def unit(norm):assert norm
# Verify the four defining degree-one kernels and their cyclic closure in the ORIGINAL relation pairing.
def pivots(rows,ncols):
 data=[row[:]for row in rows];rank=0;out=[]
 for col in range(ncols):
  choice=next((j for j in range(rank,len(data))if data[j][col]),None)
  if choice is None:continue
  data[rank],data[choice]=data[choice],data[rank];iv=pow(data[rank][col],-1,prime);data[rank]=[co*iv%prime for co in data[rank]]
  for j in range(len(data)):
   if j!=rank:
    co=data[j][col]
    if co:data[j]=[(a-co*b)%prime for a,b in zip(data[j],data[rank])]
  out.append(col);rank+=1
  if rank==len(data):break
 return out
raw=candidate.relations.to_list();point_minors=[]
for j in range(4):
 pp=points[2+j];target=points[2+(j+1)%4];MM=[[sum((F(raw[4*i+ell][col])*pp[ell]for ell in range(4)),F.zero)for col in range(6)]for i in range(4)]
 assert all(not sum((target[i]*MM[i][col]for i in range(4)),F.zero)for col in range(6));assert any(co.norm()for co in target)
 sampled=[[sample(co)for co in row]for row in MM];rr=pivots([list(row)for row in zip(*sampled)],4);assert len(rr)==3;cc=pivots([sampled[i]for i in rr],6);assert len(cc)==3;det=F.zero
 for perm in itertools.permutations(range(3)):
  term=F((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=MM[rr[a]][cc[b]]
  det+=term
 assert det.norm();point_minors.append({'point':j,'rows':rr,'columns':cc});print('ORIGINAL_FOUR_POINT_KERNEL_PASS',j,flush=True)
fil=certify(candidate.wd,F,sample,prime,spaces,points,table,witness['full'],unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197;fil['verified_nonzero_base_field_norm_count']=len(norms)
assert candidate.HD==[1,4,6,4,1,0] and candidate.report['outer_rank']==4 and candidate.report['middle_rank']==6
report={'status':'PASS','scope':'ENTIRE fixedprojection U=<ab,ad,bd-a²,cd,d²-ac,b²+c²>, scalarcyclic+/-i,c0. ExactlyONEAS4classper sign;fullgradedAutGm.',
 'classification':'TheuniquequadraticcandidatefromthecompanionfullcandidatecoverisKoszul/AS4withHS(1-t)^-4. Alltwelvenormalizedtopsareonefullnormalizerorbit. FullgradedAutGm.',
 'candidate_dependency':'certificates/scalar_quarter_two_point_balanced_nondeg_binary_zero_candidates_certificate.json','original_dual_H':candidate.HD,'auxiliary_base_field':'QQ(i,sqrt5,sqrt7);theta=i+sqrt5+sqrt7,minpolytheta8-44theta6+542theta4+964theta2+841','auxiliary_square':'D=(7-4sqrt7)*(5+2i sqrt5)/3','original_four_point_kernel_minors':point_minors,
 'filtration':fil,'ideal_point_subsets':witness['ideal_point_subsets'],'filtration_witness':str(path.relative_to(ROOT)),'filtration_witness_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'finite_field_embedding_for_pivot_choices_only':witness['pivot_embedding'],
 'regularity_argument':'OriginalE=A! isfinite14641/zero5,withperfectFrobeniuspairingsfromoriginalW. AuxiliaryquadraticetalealgebraDnonzero;all197matrixdeterminantnormsarenonzeroinbasealgebraicfield,sounitsunderbothrootembeddings. All11idealcolonidentitiesandoriginalflatteningmapsreplayedexactly. Koszulfiltration=>E/A Koszul;finiteFrobeniusduality=>AS4andHS4. No inferencefromfiniteprimalgrowth.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['AlladditionalQofthisconfigurationexceptthethreefixedprojectionsremainopen.','Otheruniformtypes/rankdrops/generalbase/globalAS4classificationandauditsremainopen.','Onlygradedautomorphismsareclaimed,notallnongradedmapsbeinggraded.']}
(ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_zero_complete_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_FIXED_BINARY_ZERO_ONE_AS4_CLASS_FULL_AUT_Gm',flush=True)
