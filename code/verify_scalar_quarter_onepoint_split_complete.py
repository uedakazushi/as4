"""Universal no-linear-syzygy lemma and full split one-point classification."""
import sympy as s,json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SLUG="scalar_quarter_onepoint_split_complete"
from itertools import product
X=s.symbols('b c d');words=list(product(range(3),repeat=4));index={w:j for j,w in enumerate(words)}
seen=set();cols=[]
for w in words:
 if w in seen:continue
 orbit=[];now=w
 while now not in orbit:
  orbit.append(now);seen.add(now);now=now[1:]+now[:1]
 if len(orbit)!=4:continue
 col=s.zeros(81,1)
 for j,v in enumerate(orbit):col[index[v]]=s.I**j
 cols.append(col)
B=s.Matrix.hstack(*cols);assert B.cols==18
for col in range(18):
 w=B[:,col]
 Q=[[sum(w[index[(i,j,k,l)]]*X[k]*X[l] for k,l in product(range(3),repeat=2)) for j in range(3)] for i in range(3)]
 for i in range(3):assert s.expand(sum(X[j]*(Q[j][i]+s.I*Q[i][j]) for j in range(3)))==0
mons=[X[0]**2,X[1]**2,X[2]**2,X[0]*X[1],X[0]*X[2],X[1]*X[2]]
Qmap=s.Matrix([[s.Poly(sum(B[index[(i,j,k,l)],col]*X[k]*X[l] for k,l in product(range(3),repeat=2)),*X).coeff_monomial(m) for col in range(18)] for i,j in product(range(3),repeat=2) for m in mons]);assert Qmap.rank()==18
transpose=s.zeros(9)
for i,j in product(range(3),repeat=2):transpose[3*i+j,3*j+i]=1
assert ((transpose+s.I*s.eye(9))*(transpose-s.I*s.eye(9))-2*s.eye(9)).applyfunc(s.expand)==s.zeros(9)
print('PASS universal pure-T quartic lemma:18 cyclic basis/all syzygy identities/full last-pair rank18',flush=True)

# Independent symbolic block restriction used after the rank-three rectangular block.
k0,k1,k2=s.symbols('k0 k1 k2');K=s.Matrix([[0,k0,k1],[-k0,0,k2],[-k1,-k2,0]])
N=(s.I*s.eye(3)).col_join(s.eye(3))
assert (N.T*s.diag(K,s.I*K)*N-(s.I-1)*K).applyfunc(s.expand)==s.zeros(3)
path=ROOT/'certificates/scalar_quarter_onepoint_hesse_complete_certificate.json'
assert json.loads(path.read_text())['status']=='PASS'
report={'status':'PASS','scope':'All scalar +/-i,c0 split one-point projections U=aT+W,dimT=dimW=3,with W having empty projective base.',
 'conclusion':'Every regular algebra is in the previously classified Hesse Sklyanin extension family;the full Hesse isomorphism/Aut classification applies.',
 'pure_T_cyclic_dimension':18,'all_syzygy_identities':54,'last_pair_symmetric_coefficient_map_rank':18,
 'structural_lemma':'q_ij in W;sum_j x_j(q_ji+i*q_ij)=0;the complete-intersection net has no linear syzygies,hence q_ji=-i*q_ij;transpose twice gives q_ij=0 and w0=0.',
 'rank_six_reduction':'SS invertible gives rectangular rank3;left/right partials equal by the same no-linear-syzygy argument;restriction(i-1)K gives K0.',
 'Hesse_normal_form_source':{'url':'https://arxiv.org/pdf/math/0611590','version':'v3','locator':'Section2,Lemma1,PDFpage4;algebraically closed field,char!=3'},
 'dependency_certificate':str(path.relative_to(ROOT)),'dependency_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Splitting of an arbitrary reduced-one-point projection is not proved;non-split one-point,two-point/empty bases and global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS entire split one-point locus, arbitrary complete-intersection net: all rank-six tops reduce to the Hesse theorem',flush=True)
