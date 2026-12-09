"""Fresh conic pencil and exact logarithmic-derivative rank for generic S4.
The elementary irreducibility criterion and the geometric lifting are proved in
its accompanying text; no absolute-factorization oracle or GF sample is used.
"""
from pathlib import Path
import hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];st=time.monotonic();SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_four_sheet_monodromy';ip=ROOT/'research_inputs'/(SLUG+'.json');D=json.loads(ip.read_text())
for p in D['dependencies']:assert hashlib.sha256((ROOT/p['path']).read_bytes()).hexdigest()==p['sha256']
parent=json.loads((ROOT/D['dependencies'][0]['path']).read_text());src=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ctx=fmpq_mpoly_ctx.get(('hh','y','t','z'),ordering='lex');h,y,t,z=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);pairs={(2,0):(0,0),(1,1):(0,1),(0,2):(1,1),(1,0):(0,2),(0,1):(1,2),(0,0):(2,2)};M=[]
for p in parent['quadrics']:
 q=fmpq_mpoly(p,src);m=[[zero for j in range(3)]for i in range(3)]
 for ex,c in q.to_dict().items():
  i,j=pairs[ex[:2]];term=ctx.from_dict({ex[2:]+(0,):c if i==j else c/2});m[i][j]+=term
  if i!=j:m[j][i]+=term
 M.append(m)
N=[[M[1][i][j]+z*M[0][i][j]for j in range(3)]for i in range(3)];det=N[0][0]*(N[1][1]*N[2][2]-N[1][2]*N[2][1])-N[0][1]*(N[1][0]*N[2][2]-N[1][2]*N[2][0])+N[0][2]*(N[1][0]*N[2][1]-N[1][1]*N[2][0]);C=fmpq_mpoly(D['pencil_cubic'],ctx);pref=fmpq_mpoly(D['determinant_prefactor'],ctx);assert det==pref*C and C.degrees()[-1]==3
lc=fmpq_mpoly_ctx.get(('t','z'),ordering='lex');tt,zz=lc.gens();lo=lc.constant(1);P=fmpq_mpoly(D['specialized_cubic'],lc);assert C.compose(2*lo,lc.constant(0),tt,zz)==D['specialized_cubic_content']*P;assert P.degrees()==(6,3)
Pt=P.derivative(0);Pz=P.derivative(1);cols=[];gradient=[]
for i in range(6):
 for j in range(4):
  g=tt**i*zz**j;cols.append(P*g.derivative(1)-g*Pz);gradient.append(Pt.to_dict().get((i,j),0))
for i in range(7):
 for j in range(3):
  g=tt**i*zz**j;cols.append(-P*g.derivative(0)+g*Pt);gradient.append(Pz.to_dict().get((i,j),0))
mons=sorted(set(m for c in cols for m in c.monoms()));ds=[c.to_dict()for c in cols];A=fmpq_mat([[q.get(m,0)for q in ds]for m in mons]);assert [A.nrows(),A.ncols()]==D['logarithmic_matrix_shape'];assert A*fmpq_mat([[c]for c in gradient])==fmpq_mat(A.nrows(),1)
rank=A.rank();assert rank==D['logarithmic_matrix_rank']==44
# A literal nonzero 44x44 rational minor accompanies the full rank check.
RT,rr=A.transpose().rref();rows=[]
for i in range(rr):rows.append(next(j for j in range(RT.ncols())if RT[i,j]))
R,rc=A.rref();columns=[]
for i in range(rc):columns.append(next(j for j in range(R.ncols())if R[i,j]))
minor=fmpq_mat([[A[i,j]for j in columns]for i in rows]).det();assert len(rows)==len(columns)==44 and minor
co=[lc.constant(0)for _ in range(4)]
for ex,c in P.to_dict().items():co[ex[1]]+=lc.from_dict({(ex[0],0):c})
d,c,b,a=co;disc=b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
sf=fmpq_mpoly(D['discriminant_squarefree_part'],lc);assert disc==D['discriminant_scalar']*sf
assert a==lc.constant(-52)
u=fmpq_poly([sf.to_dict().get((i,0),0)for i in range(9)]);g,be0,be1=u.xgcd(u.derivative());assert g==1 and be0*u+be1*u.derivative()==1
report={'status':'PASS_FIRST_FORM_GENERIC_FOUR_SHEET_GEOMETRIC_MONODROMY_S4','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'search_performed_priority_unconfirmed','original_conic_pencil_determinant_exact':True,'pencil_cubic_terms':len(C.to_dict()),'specialization_h_y':[2,0],'specialized_content':8,'logarithmic_matrix_shape':[A.nrows(),A.ncols()],'QQ_rank':rank,'kernel_dimension':1,'nonzero_minor_rows':rows,'nonzero_minor_columns':columns,'nonzero_minor_determinant':str(minor),'gradient_kernel_exact':True,'discriminant_identity_exact':True,'degree8_discriminant_part_squarefree_Bezout':True,'squarefree_Bezout_coefficients':[str(be0),str(be1)],'argument':'Squarefree specialized cubic has only one bounded closed-logform. Distinct absolute factors would contribute independent logarithmic derivatives, contradiction. Finite etale specialization lifts geometric irreducibility; nonsquare discriminant gives S3 on three singular conics/pair partitions. Constructed fourpoint cover is integral (638), hence transitive G<=S4; S3 pairing image forces G=S4.','limitations':['Only fourpoint monodromy over K(h,y,t); full twelvepoint group not identified.','No candidate exhaustion or all-closed AS regularity.','Independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
