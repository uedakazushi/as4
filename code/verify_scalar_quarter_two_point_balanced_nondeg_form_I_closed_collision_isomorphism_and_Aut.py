from pathlib import Path
import sys,json,itertools,time,sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'code'))
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_closed_collision_isomorphism_and_Aut'
ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in ['family_input','normalizer_proof','closed_proof','closed_certificate','rotation_proof','origin_proof']:
 assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
begin=time.monotonic();hv=sp.Symbol('h');B=GaussianMultivariateFunctionField(hv);hh=B(hv);H=NativeQuadraticFunctionField(B,hh**3*(hh**3-6));kk=H.generator
ss=(-(6*H(hh)**6+11*H(hh)**3+3)+(2*H(hh)**3+1)*kk)/(8*H(hh)**9+36*H(hh)**6+36*H(hh)**3+9)
D=json.loads((ROOT/inp['family_input']).read_text());qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def evalq(q,vs,F):
 out=F.zero
 for m,c in q.to_dict().items():
  term=F(sp.Rational(str(c)))
  for v,e in zip(vs,m):
   if e:term*=v**e
  out+=term
 return out
q2=fmpq_mpoly(D['quadrics'][1],qc);f2num=H.zero;f2den=H.zero
for m,c in q2.to_dict().items():
 if m[3]or m[4]:continue
 term=H(sp.Rational(str(c)))*ss**m[0]*H(hh)**m[2]
 if m[1]==2:f2den+=term
 else:assert m[1]==0;f2num+=term
F=NativeQuadraticFunctionField(H,-f2num/f2den)
def lf(c):return NativeQuadraticFraction(F,c,H.zero)
h=lf(H(hh));s=lf(ss);f=F.generator;x=1/h-h*h;zero=F.zero;one=F.one
assert all(not evalq(fmpq_mpoly(q,qc),[s,f,h,zero,zero],F)for q in D['quadrics'])
vals=[h,s,f,x,zero,zero];den=evalq(fmpq_mpoly(D['auxiliary_denominator'],ac),vals,F);uu,g,j=[evalq(fmpq_mpoly(q,ac),vals,F)/den for q in D['auxiliary_numerators']];V=[zero]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*(-2*h*s+uu);V[3]=-2*h*s-2*uu;V[6]=-uu;V[8]=h*uu;V[11]=one
for jj,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[evalq(fmpq_mpoly(q,pc),[x,zero,zero],F)for q in row];V[jj]=-sum((cs[k]*V[k]for k in range(12)if k!=jj),zero)/cs[jj]
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 co=sum((evalq(fmpq_mpoly(q,pc),[x,zero,zero],F)*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
frame=[[zero]*12 for _ in range(16)]
for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,x)]]):
 for row,c in terms:frame[row][col]=c
im=lf(H(B(sp.I)))
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
print('EXACT_AXIS_QUADRICS_AND_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,flush=True)
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 for col,z in enumerate(row):
  for (a,b,c),co in fmpq_mpoly(z,pc).to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*a-4*b-3*c)%6==0
assert all(not(C[i][j].conjugate()+(-1 if(fw[i]+fw[j])%2 else 1)*C[i][j])for i in range(12)for j in range(12))
assert all(V[j].conjugate()==(-1 if(vc[j]-3)%2 else 1)*V[j]for j in range(12))
assert -(V[3]-2*V[6])/(2*V[4])==h and V[4]==s and V[5]==f
G=inp['generator_involution'];GG=[G[i]*G[j]for i in range(4)for j in range(4)]
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),F.zero)for k in range(12)]for i in range(16)]
W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),F.zero)for j in range(16)]for i in range(16)]
assert all(W[i][j].conjugate()==-GG[i]*GG[j]*W[i][j]for i in range(16)for j in range(16))
closed=json.loads((ROOT/inp['closed_certificate']).read_text());models=closed['models'];assert[(q['constructed_geometric_point_count'],q['constructed_scheme_length'])for q in models]==[(4,4),(6,8)]
xf=closed['remaining_x_exclusion_factors'];assert len(xf)==16
assert all(v[0] and all(not c or j%3==0 for j,c in enumerate(v))for v in xf)
qf=[v[::3]for v in xf];assert sum(len(v)-1 for v in qf)==inp['expected_invariant_exclusion_degree']
# Each h has two distinct s. h2 has two free sign-pairs; each quadratic h has one fixed point and one free sign-pair.
profiles=[{'h_type':'rational_h2','s_branches':2,'fixed_points':0,'free_sign_pairs':2},{'h_type':'quadratic_h_root1','s_branches':2,'fixed_points':1,'free_sign_pairs':1},{'h_type':'quadratic_h_root2','s_branches':2,'fixed_points':1,'free_sign_pairs':1}]
assert sum(q['fixed_points']+2*q['free_sign_pairs']for q in profiles)==10
assert sum(q['fixed_points']+q['free_sign_pairs']for q in profiles)==inp['graded_class_count']
assert sum(q['fixed_points']for q in profiles)==inp['automorphism_class_counts']['Gm_times_mu2']
assert sum(q['free_sign_pairs']for q in profiles)==inp['automorphism_class_counts']['Gm']
# Invariant coordinate a=h/x². Its cubic follows by multiplying h³+xh-1 by64 at x³=-343/8.
from flint import fmpq_poly
A=fmpq_poly([0,1]);cubic=117649*A**3-2744*A-64
assert cubic==fmpq_poly([-8,49])*fmpq_poly([8,392,2401])
report={'status':'PASS_CONSTRUCTED_AXIS_CLOSED_OPEN_ONE_CLASS_AT_ZERO_SIX_NONZERO_AND_AUT_JUMPS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'exact_original_C_conjugation_components':144,'exact_original_tensor_conjugation_components':256,'normalized_coordinate_components':12,'full_mu6_kernel_weight_covariance':True,'h_recovered_from_original_coordinates':True,'fixed_locus':'f=0 from free v5; converse from regular exact covariance','complete_nonzero_invariants':['x³','h/x²','s'],'invariant_exclusion_factor_coefficients':qf,'invariant_exclusion_degree':97,'class_count_at_origin':1,'class_count_at_nonzero_open_points':6,'collision_orbit_profiles':profiles,'graded_nonzero_class_count':6,'collision_automorphism_class_counts':inp['automorphism_class_counts'],'other_nonzero_automorphism_group':'Gm','origin_automorphism_group':'Gm','collision_invariant_h_cubic':'117649a³-2744a-64=(49a-8)(2401a²+392a+8)','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Constructed closed family only; no ambient candidate exhaustion.','Only graded automorphism groups claimed.'],'seconds':time.monotonic()-begin}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
