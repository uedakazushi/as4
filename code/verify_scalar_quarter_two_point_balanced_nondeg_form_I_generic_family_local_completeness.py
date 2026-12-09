from pathlib import Path
import json,itertools,functools,time,hashlib
from flint import fmpq,fmpq_mat,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_local_completeness';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','isomorphism_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());import sys;sys.path.insert(0,str(ROOT/'code'));from scalar_quarter_fixed_projection_kernel import PAIRS
bc=fmpq_mpoly_ctx.get(('af','kk'),ordering='lex');af,kk=bc.gens();z=bc.constant(0);one=bc.constant(1);mods=[af**2-bc.constant(fmpq(7,178**2))*(-71+24*kk),kk**2+5]
def red(q):
 for m in mods:q=q%m
 return q
bf=3*(-17+7*kk)/178;V=[-6*af,(29+9*kk)/89,-12*af,(91-27*kk)/89,(-20+3*kk)/89,-2*af,-bf,af,bf,-2*af,-6*af,one]
assert all(not red(fmpq_mpoly(q,bc)-u)for q,u in zip(inp['seed_v'],V))
pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');N0=[[fmpq_mpoly(c,pc).to_dict().get((0,0,0),fmpq(0))for c in row]for row in D['global_kernel_numerator']];C=[[z for _ in range(12)]for _ in range(12)];der=[[[fmpq(0)for _ in range(12)]for _ in range(12)]for _ in range(11)]
for row,(i,j)in enumerate(PAIRS):
 C[i][j]=red(sum((co*V[k]for k,co in enumerate(N0[row])),z));C[j][i]=-C[i][j]
 for k in range(11):der[k][i][j]=N0[row][k];der[k][j][i]=-N0[row][k]
@functools.cache
def pf(ix):
 if not ix:return one
 return red(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z))
# Derivative by the Pfaffian cofactor formula, all 8-set polynomials.
sets=[tuple(range(6))+tail for tail in itertools.combinations(range(6,12),2)];J=[]
for ix in sets:
 assert not pf(ix)
 row=[]
 for k in range(11):
  q=z
  for a in range(8):
   for b in range(a+1,8):q+=(-1 if (a+b+1)%2 else 1)*der[k][ix[a]][ix[b]]*pf(ix[:a]+ix[a+1:b]+ix[b+1:])
  row.append(red(q))
 J.append(row)
# Independent recurrence for all 165 derivatives, alongside the cofactor formula.
@functools.cache
def dpf(ix,k):
 if not ix:return z
 return red(sum(((-1 if j%2==0 else 1)*(der[k][ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])+C[ix[0]][ix[j]]*dpf(ix[1:j]+ix[j+1:],k))for j in range(1,len(ix))),z))
assert all(J[i][k]==dpf(ix,k)for i,ix in enumerate(sets)for k in range(11))
# Find and verify an eleven-row minor by exact elimination in this etale algebra.
mons=list(itertools.product(range(2),range(2)));where={m:i for i,m in enumerate(mons)}
def unit_norm(q):
 M=fmpq_mat(4,4)
 for j,(a,b)in enumerate(mons):
  for m,c in red(q*af**a*kk**b).to_dict().items():M[where[m],j]=c
 return M.det()
def inv(q):
 M=fmpq_mat(4,4)
 for j,(a,b)in enumerate(mons):
  for m,c in red(q*af**a*kk**b).to_dict().items():M[where[m],j]=c
 b=fmpq_mat(4,1);b[where[(0,0)],0]=1;ans=M.solve(b);return sum((ans[i,0]*af**a*kk**b for i,(a,b)in enumerate(mons)),z)
assert sets[:11]==[tuple(ix)for ix in inp['selected_8sets']] and inp['selected_pf_row_indices']==list(range(11))
A=[row[:]for row in J[:11]];det=one
for col in range(11):
 pivot=A[col][col];assert unit_norm(pivot);det=red(det*pivot);pinv=inv(pivot)
 for i in range(col+1,11):
  if not A[i][col]:continue
  fac=red(A[i][col]*pinv)
  for j in range(col,11):A[i][j]=red(A[i][j]-fac*A[col][j])
assert str(det)==inp['minor_determinant'] and str(unit_norm(det))==inp['minor_norm'] and unit_norm(det)
assert unit_norm(pf(tuple(range(6)))) and unit_norm(V[4])
# Kernel mu6 covariance transports the rank statement to the other cubic roots.
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
for row,(i,j)in enumerate(PAIRS):
 for col,entry in enumerate(D['global_kernel_numerator'][row]):
  for (a,b,cc),co in fmpq_mpoly(entry,pc).to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*a-4*b-3*cc)%6==0
# All four special defining-quadrics/Jacobian and the cubic derivative are units.
s,f=V[4],V[5];assert not red(89*s*s+40*s+5) and not red(7*s*s+5*f*f);assert unit_norm(6*f*(89*s+20))
report={'status':'PASS_FIRST_FORM_ORIGINAL_PF_JACOBIAN11_FORMAL_LOCAL_COMPLETENESS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'search_performed_priority_unconfirmed','original_border_Pfaffians_vanish_on_full_seed_algebra':15,'Jacobian_entries_checked_by_two_formulas':165,'minor_size':11,'minor_determinant':str(det),'minor_norm':str(unit_norm(det)),'principal_Pf_and_v4_units':True,'mu6_global_kernel_covariance':True,'all_twelve_seed_points_covered':True,'generic_constructed_fiber_reduced_isolated_point_count':12,'limitations':['Formal completeness only at the known seed branches and a corresponding local open neighborhood. Other disjoint generic components are not excluded.','No statement of AS regularity at every closed parameter, global classification, independent audit or novelty.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
