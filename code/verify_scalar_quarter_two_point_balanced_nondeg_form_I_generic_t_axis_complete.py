from pathlib import Path
import json,gzip,hashlib,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat,nmod_poly,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_t_axis_complete';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','quadric_input','quadric_proof','prior_bound_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['quadric_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();z=pc.constant(0);o=pc.constant(1);L=[[fmpq_mpoly(c,pc)for c in row]for row in D['linear_rows']];free=inp['free_indices'];assert free==[0,1,3,4,5,6,8,9,11]
G=[[z]*3 for _ in range(12)];G[0][0]=pc.constant(fmpq(-1,2));G[7][0]=pc.constant(fmpq(1,4));G[2][0]=x/2;G[2][1]=pc.constant(fmpq(3,2));G[10][2]=o
T=[[z]*12 for _ in range(9)];T[0][0]=o;T[0][7]=pc.constant(2)
for j,k in enumerate(free[1:],1):T[j][k]=o
E=[[o if i==k else z for k in free]for i in range(12)]
def mm(A,B):return [[sum((a*B[k][j]for k,a in enumerate(row)),z)for j in range(len(B[0]))]for row in A]
LG=mm(L,G);assert LG==[[o if i==j else z for j in range(3)]for i in range(3)];GL=mm(G,L);Pi=[[((o if i==j else z)-GL[i][j])for j in range(12)]for i in range(12)];B=mm(Pi,E)
assert mm(T,B)==[[o if i==j else z for j in range(9)]for i in range(9)];assert not any(c for row in mm(L,B)for c in row);assert not any(c for row in mm(T,G)for c in row);assert mm(B,T)==Pi
print('PASS_ALL_COEFFICIENTS_GLOBAL_SPLIT_KERNEL_FIVE_MATRIX_IDENTITIES',time.monotonic()-st,flush=True)
p=inp['prime'];point=inp['point'];ctx=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)),p);u=ctx.gens();zero=ctx.constant(0)
def ev(poly):
 a=sum((c*point[0]**int(m[0])*point[1]**int(m[1])*point[2]**int(m[2])for m,c in poly.to_dict().items()),fmpq(0));return int(a.numerator)*pow(int(a.denominator),-1,p)%p
v=[sum((ev(c)*u[k]for k,c in enumerate(row)),zero)for row in B];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((ev(fmpq_mpoly(c,pc))*v[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
def evaluate_quad(ss):
 out=zero
 for m,c in fmpq_mpoly(ss,src).to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for j in range(3):co=co*pow(point[j],int(m[12+j]),p)%p
  term=ctx.constant(co)
  for j in range(12):
   if m[j]:term*=v[j]**int(m[j])
  out+=term
 return out
Q=[evaluate_quad(ss)for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];Pf=[pf(ix)for ix in itertools.combinations(range(12),8)]

for key in ['parent_exhaustion_input','parent_exhaustion_certificate','parent_exhaustion_proof','parent_literal_data','necessity_proof','necessity_certificate','AS_family_proof','AS_seed_proof','normalizer_proof','reflection_input','reflection_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
oldinp=json.loads((ROOT/inp['parent_exhaustion_input']).read_text());oldcert=json.loads((ROOT/inp['parent_exhaustion_certificate']).read_text());needcert=json.loads((ROOT/inp['necessity_certificate']).read_text());assert oldcert['status']=='PASS_CONDITIONAL_GENERIC_FIRST_I_EXHAUSTION_TWELVE_AS_POINTS'and needcert['status']=='PASS_ALL_NONZERO_T_AXIS_AS_THREE_LINEAR_NECESSITIES';assert oldcert['input_sha256']==hashlib.sha256((ROOT/inp['parent_exhaustion_input']).read_bytes()).hexdigest();assert oldinp['literal_data']==inp['parent_literal_data']and oldinp['family_input']==inp['family_input']and oldinp['quadric_input']==inp['quadric_input']
# The full495 source family is essential on this axis; a previous33subset losesrank.
source=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+Pf;assert len(source)==1170;ds=[q.to_dict()for q in source];mons=[]
for tt in itertools.combinations_with_replacement(range(9),4):
 ex=[0]*9
 for j in tt:ex[j]+=1
 mons.append(tuple(ex))
rows=inp['M4_minor_rows'];cols=inp['M4_minor_source_columns'];det=int(nmod_mat([[int(ds[j].get(mons[i],0))for j in cols]for i in rows],p).det());assert det==inp['M4_determinant']==564
bu=list(u);bu[8]=zero;bq=[q.compose(*bu)for q in Q];bp=[q.compose(*bu)for q in Pf];bs=[q*u[i]*u[j]for q in bq for i in range(8)for j in range(i,8)]+bp;bd=[q.to_dict()for q in bs];bm=[]
for tt in itertools.combinations_with_replacement(range(8),4):
 ex=[0]*9
 for j in tt:ex[j]+=1
 bm.append(tuple(ex))
bc=inp['boundary_minor_columns'];bdet=int(nmod_mat([[int(bd[j].get(e,0))for j in bc]for e in bm],p).det());assert bdet==inp['boundary_determinant']==395
literal=json.loads(gzip.decompress((ROOT/inp['parent_literal_data']).read_bytes()));vals=[]
for key in ['sextic_coefficients','coordinate_coefficients','tangent_coefficients']:
 for n,d in literal[key]:
  nn=fmpq_mpoly(n,pc);dd=fmpq_mpoly(d,pc);assert ev(dd);vals.append(ev(nn)*pow(ev(dd),-1,p)%p)
f6=nmod_poly(vals[:6]+[1],p);aa=[nmod_poly(vals[6+6*i:12+6*i],p)for i in range(8)];tt=[nmod_poly(vals[54+6*i:60+6*i],p)for i in range(8)];cg=[[nmod_poly([],p)]*12 for _ in range(12)]
for i in range(12):
 for j in range(i+1,12):
  zz=nmod_poly([],p)
  for ex,co in C[i][j].to_dict().items():
   k=next(k for k in range(9)if ex[k]);assert sum(ex)==1;zz+=int(co)*(aa+[nmod_poly([1],p)])[k]
  cg[i][j]=zz%f6;cg[j][i]=-cg[i][j]
R=inp['rank_four_pivot'];Norm=nmod_mat(24,24,p)
for i in range(4):
 for j in range(4):
  for k in range(6):
   z=cg[R[i]][R[j]]*nmod_poly([0]*k+[1],p)%f6
   for l in range(6):Norm[6*i+l,6*j+k]=int(z[l])
ndet=int(Norm.det());assert ndet==inp['rank4_norm_determinant']==578
@functools.cache
def dualmon(e):
 a,b=nmod_poly([1],p),nmod_poly([],p)
 for i,n in enumerate(e):
  for j in range(n):a,b=a*aa[i]%f6,(a*tt[i]+b*aa[i])%f6
 return a,b
image=[]
for e in inp['image_basis_exponents']:
 z=dualmon(tuple(e));image.append([int(z[i][j])for i in range(2)for j in range(6)])
idet=int(nmod_mat([[image[j][i]for j in range(12)]for i in range(12)],p).det());assert idet==inp['image_determinant']==922
print('PASS_GENERIC_T_AXIS_UPPER24_AND_SPECIALIZED_QUOTIENT12_POSITIVE_MINORS',det,bdet,ndet,idet,time.monotonic()-st,flush=True)
# Reconstruct the h=1 curve through the four known AS seed points.
fctx=fmpq_mpoly_ctx.get(('s','f','t'));fs,ff,ft=fctx.gens();fz=fctx.constant(0);fo=fctx.constant(1);qs=fmpq_mpoly_ctx.get(('hh','x','y','t','v4','v5'))
def feval(ss):return fmpq_mpoly(ss,qs).compose(fo,fz,fz,ft,fs,ff)
qaff=[feval(ss)for ss in D['quadrics']];aden=feval(D['auxiliary_denominator']);aux=[]
for ss in D['auxiliary_numerators']:
 q,r=divmod(feval(ss),aden);assert not r;aux.append(q)
au,ag,aj=aux;av=[fz]*12;av[4]=fs;av[5]=ff;av[7]=ag;av[9]=aj;av[11]=fo;av[1]=2*(-2*fs-ft*ff+au);av[3]=-2*fs-2*au;av[6]=ft*ff-au;av[8]=au
lc=[[fmpq_mpoly(c,pc).compose(fz,fz,ft)for c in row]for row in D['linear_rows']];num=-sum((lc[0][j]*av[j]for j in range(12)if j!=0),fz);av[0],rem=divmod(num,lc[0][0]);assert not rem;av[2]=-fmpq(3,2)*sum((lc[1][j]*av[j]for j in range(12)if j!=2),fz);av[10]=-sum((lc[2][j]*av[j]for j in range(12)if j!=10),fz);assert all(not sum((c*v for c,v in zip(row,av)),fz)for row in lc)
fc=fmpq_mpoly_ctx.get(('s','f','t','r'));S,F,Tt,Rad=fc.gens();FZ=fc.constant(0);FO=fc.constant(1)
def hom(poly,d):return fc.from_dict({tuple(map(int,ex))+(d-int(ex[0])-int(ex[1]),):co for ex,co in poly.to_dict().items()})
V=list(map(lambda q:hom(q,1),av));Qh=[hom(q,2)for q in qaff];assert V[4]==S and V[5]==F and V[11]==Rad;assert not V[3]+2*Tt*V[5]-2*V[6]+2*V[4]
Jdata=json.loads((ROOT/inp['reflection_input']).read_text())
def fpar(ss):return fmpq_mpoly(ss,pc).compose(FZ,FZ,Tt)
JV=[sum((fpar(co)*V[k]for k,co in enumerate(row)),FZ)for row in Jdata['reflection_T']];SJ,FJ,RJ=S+F*Tt,-F,-8*S-4*F*Tt-Rad
assert all(q.compose(SJ,FJ,Tt,RJ)==v for q,v in zip(V,JV));assert [SJ,FJ,RJ]==[fmpq_mpoly(ss,fc)for ss in inp['family_reflection_coordinate_map']]
# Full diagonal covariance and the t sign change, checked in the originalkernel.
fw=inp['frame_weights_mod6'];pairs=list(itertools.combinations(range(12),2));vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in D['compact_free_rows']]
for row,(i,j)in zip(D['global_kernel_numerator'],pairs):
 for col,ss in enumerate(row):
  for(exx,eyy,ett),co in fmpq_mpoly(ss,pc).to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*int(exx)-4*int(eyy)-3*int(ett))%6==0
assert all(q.compose(-S,F,-Tt,-Rad)==(-1 if vc[j]%2 else 1)*q for j,q in enumerate(V))
# Diagonalize J and identify its two-point quotient and the Pfaffian factor.
dc=fmpq_mpoly_ctx.get(('U','f','w','t'));U,FD,W,TD=dc.gens();dz=dc.constant(0)
def diag(q):return q.compose((U-TD*FD)/2,FD,TD,W-2*U)
qd=list(map(diag,Qh));binary=(TD*TD-7)*W*W+TD*(2*TD*TD-5)*FD*W+(TD**4-7*TD*TD+9)*FD*FD
assert qd[0]==(3*U*U+2*W*W-2*TD*FD*W-(TD*TD-6)*FD*FD)/4;assert qd[1]+(TD*TD-7)*qd[0]==binary/2
assert fmpq_poly([-7,0,1]).gcd(fmpq_poly([0,-5,0,2]))==fmpq_poly([1]);assert(TD*(2*TD*TD-5))**2-4*(TD*TD-7)*(TD**4-7*TD*TD+9)==9*(4*TD*TD-7)*(TD*TD-4)
Cfam=[[FZ]*6 for _ in range(6)]
for row,(i,j)in zip(D['global_kernel_numerator'],pairs):
 if j<6:
  q=sum((fpar(co)*V[k]for k,co in enumerate(row)),FZ);Cfam[i][j]=q;Cfam[j][i]=-q
@functools.cache
def pfam(ix):
 if not ix:return FO
 return sum(((-1 if j%2==0 else 1)*Cfam[ix[0]][ix[j]]*pfam(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),FZ)
Pfamily=pfam(tuple(range(6)));assert diag(Pfamily)==-U*(FD*TD+W)*(2*FD*TD**3-5*FD*TD-(TD*TD+2)*W);assert Pfamily.compose(S,F,FZ,Rad)==4*S*(4*S+Rad)**2
q10=Qh[0].compose(S,F,FZ,FO);q20=Qh[1].compose(S,F,FZ,FO);assert 10*q10-q20==89*S*S+40*S+5;assert q20/3==7*S*S+5*F*F;assert 40**2-4*89*5==-180;assert 89*fmpq(1,16)-10+5==fmpq(9,16)
# The inherited AS proof is reapplied to this curve through ALL four ASseedpoints.
# Finiteflat degree4 follows from the nonzero binaryclassquadric and monicU².
# Every genericcomponent has a seedpoint, so each internal-degree barcomplex
# remains exact at the genericpoint. No allclosed Koszul open is inferred.
mc=fmpq_mpoly_ctx.get(('u','z','Y'));mu,mz,mY=mc.gens();Aq=mu-7;Bq=mu*(2*mu-5);Cq=mu*(mu*mu-7*mu+9);curve=Aq*mz*mz+Bq*mz+Cq
assert(2*Aq*mz+Bq)**2-9*mu*(4*mu-7)*(mu-4)==4*Aq*curve
report={'status':'PASS_GENERIC_T_AXIS_COMPLETE_TWELVE_AS_POINTS_TWO_CLASSES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','source_identity_base_change':'102 rational coefficient denominators nonzero onx=y0 checked atp1009,t3; parent exactQQidentities specialize, not numericalvanishing inference.','original_threeL_necessity_dependency':needcert['status'],'full_M4_shape':[495,1170],'M4_nonzero471minor':det,'boundary_shape':[330,1035],'boundary_nonzero330minor':bdet,'specialized_rank4_norm_minor':ndet,'specialized_quotient_image_minor':idet,'positive_minor_prime':p,'positive_minor_point':point,'generic_compact_length_upper':24,'specialized_Pzero_quotient_dimension':12,'h1_projective_coordinates':list(map(str,V)),'h1_projective_quadrics':list(map(str,Qh)),'allclosed_h1_projective_family_finiteflat_degree':4,'exact_reflection':['s+f*t','-f','-8*s-4*f*t-r'],'exact_t_sign_action':'t->-t,(s,f,r)->(-s,f,-r)','exact_diagonal_conics':list(map(str,qd)),'exact_binary_class_quadric':str(binary),'exact_P_diagonal':str(diag(Pfamily)),'four_AS_seed_points_dependency':inp['AS_seed_proof'],'curve_bar_specialization_argument':'All four reduced seedpoints AS; finiteetale atseed, eachcurve component meetsseed, applyfinitebarcomplexrank semicontinuity degreebydegree to curve, thenmu3conjugates.','generic_original_candidate_scheme_length':12,'generic_all_candidates_Koszul_AS':True,'generic_fixed_projection_iso_classes_per_Nak_sign':2,'generic_automorphism_group':'Gm','generic_full_iso_invariants':['u=t^2','z=t*w/f aftermu3 h1normalization'],'generic_invariant_curve':str(curve),'birational_elliptic_curve':'Y^2=u*(4*u-7)*(u-4)','allclosed_AS_classification':False,'limitations':['Only geometric generic t, not allclosed ASregularity or allclosed exhaustion.','Finiteflat degree4 projective constructed family is an allclosed statement, but its Punit AS locus is not allclosed classified here.','Full AS4 classification, independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
