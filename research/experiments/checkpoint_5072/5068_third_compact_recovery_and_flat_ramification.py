from pathlib import Path
import sys,json,time,gzip,itertools,functools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree40_open import complete_norm,qqpoly,leafpoly
st=time.monotonic();src=construct_third_model(Path('.').resolve());B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']];u=K(B(S.Symbol('u')));r=K.generator;alpha=3+2*r;delta=3-2*r;X=alpha*u*u+(1+delta)*u;Y=(1+alpha)*u+delta;Z=F.zero;O=F.one;ii=F(S.I);L=[[Z]*12 for _ in range(16)];sym=[[(1,O/2),(4,O/2)],[(3,O/2),(12,O/2)],[(7,O/2),(13,O/2),(0,-F(u))],[(11,O/2),(14,O/2)],[(15,O),(2,-O/2),(8,-O/2)],[(5,O),(10,O),(0,F(X)),(2,F(Y)/2),(8,F(Y)/2)]]
for j,col in enumerate(sym):
 for i,v in col:L[i][j]=v
H=[{1:O,4:O},{3:O,12:O},{7:O,13:O},{11:O,14:O},{15:O},{5:O}]
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):L[4*i+j][col]=ii;L[4*j+i][col]=-ii;H.append({4*i+j:1/(2*ii),4*j+i:-1/(2*ii)})
for i,row in enumerate(H):
 for j in range(12):assert sum((c*L[k][j]for k,c in row.items()),Z)==F(int(i==j))
C=[[sum((a*W[16*i+j]*b for i,a in H[x].items()for j,b in H[y].items()),Z)for y in range(12)]for x in range(12)]
assert all(C[i][j]==-C[j][i]for i in range(12)for j in range(12));LC=[[sum((L[i][j]*C[j][k]for j in range(12)if L[i][j]),Z)for k in range(12)]for i in range(16)]
for i in range(16):
 for j in range(16):assert sum((LC[i][k]*L[j][k]for k in range(12)if L[j][k]),Z)==W[16*i+j]
for i in range(16):
 for j,v in enumerate([1,1,u,u,1,u]):assert LC[i][j]*F(v)==R[i][j]
print('PASS_EXACT_COMPACT_RECOVERY_HL_I_C_SKEW_W_LCLT_AND_SOURCE_R',time.monotonic()-st,flush=True)
@functools.cache
def pf(ix):
 if not ix:return O
 return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
P=pf(tuple(range(6)));n,d=complete_norm(P);gplus=qqpoly('2*u^2+20*u+1');gy=qqpoly('2*u^4+100*u^3+421*u^2+100*u+2');g=gplus*gy;assert n.gcd(g).degree()==0 and d.gcd(g).degree()==0
old=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'))['selected_norms']
for label,row in old.items():assert qqpoly(row['num']).gcd(g).degree()==0 and qqpoly(row['den']).gcd(g).degree()==0,label
lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'))
def walk(v):
 if isinstance(v,dict):
  if set(v)=={'real','imag','den'}:assert qqpoly(v['den']).gcd(g).degree()==0
  else:
   for a in v.values():walk(a)
 elif isinstance(v,list):
  for a in v:walk(a)
def regular(v):
 if isinstance(v,GaussianMultivariateFraction):assert leafpoly(v.den).gcd(g).degree()==0
 else:regular(v.a);regular(v.b)
for v in W:regular(v)
for row in R+C:
 for v in row:regular(v)
walk(lit['four_cycle_points']);walk(lit['s_square']);walk(lit['f_square']);walk(lit['aux_square'])
out={'status':'PASS_COMPACT_MODEL_RECOVERY_AND_QSCALE_YRAMIFICATION_ALL53_UNITS','compact_P_full16_norm_numerator':str(n),'compact_P_full16_norm_denominator':str(d),'exact_HL_identity_C_skew_W_equals_LCLtranspose':True,'source_R_equals_LC_first6_diag_1_1_u_u_1_u':True,'all53_parent_rank_norms_unit_on_qplus_and_Yquartic':True,'source_all_coefficients_points_and_monic_radicands_regular':True,'qplus_degree':2,'Yramification_degree':4,'flat_not_etale_extension_proof_needed_at_Yzero':True,'seconds':time.monotonic()-st};Path('work/5068_third_compact_recovery_and_flat_ramification.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
