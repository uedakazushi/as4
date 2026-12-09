"""Exact rational identities and positive minors for conditional generic exhaustion.

Interpolation libraries and work/ files are not imported. The proof uses a
12-dimensional dual-number quotient on P=0, plus the compact upper bound24
and twelve previously proved distinct P-unit AS points.
"""
from pathlib import Path
import json,gzip,hashlib,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat,nmod_poly
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_generic_exhaustion'
st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','quadric_input','quadric_proof','known_AS_proof','split_proof','prior_bound_proof','literal_data']:
 assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256'],key
D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['quadric_input']).read_text());literal=json.loads(gzip.decompress((ROOT/inp['literal_data']).read_bytes()));free=inp['free_indices'];assert free==[0,1,3,4,5,6,8,9,11]
pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();zero=pc.constant(0);one=pc.constant(1);L=[[fmpq_mpoly(c,pc)for c in row]for row in D['linear_rows']]
G=[[zero]*3 for _ in range(12)];G[0][0]=pc.constant(fmpq(-1,2));G[2][0]=x/2;G[7][0]=pc.constant(fmpq(1,4));G[2][1]=pc.constant(fmpq(3,2));G[10][2]=one
T=[[zero]*12 for _ in range(9)];T[0][0]=one;T[0][7]=pc.constant(2)
for j,k in enumerate(free[1:],1):T[j][k]=one
E=[[one if i==k else zero for k in free]for i in range(12)]
def mm(A,B):return [[sum((a*B[k][j]for k,a in enumerate(row)),zero)for j in range(len(B[0]))]for row in A]
assert mm(L,G)==[[one if i==j else zero for j in range(3)]for i in range(3)];GL=mm(G,L);Pi=[[(one if i==j else zero)-GL[i][j]for j in range(12)]for i in range(12)];B=mm(Pi,E)
assert mm(T,B)==[[one if i==j else zero for j in range(9)]for i in range(9)];assert not any(c for row in mm(L,B)for c in row);assert not any(c for row in mm(T,G)for c in row);assert mm(B,T)==Pi
# Fresh original matrix C in the nine polynomial kernel coordinates.
cco=[]
for row in D['global_kernel_numerator']:
 nr=[fmpq_mpoly(s,pc)for s in row];cco.append([sum((nr[k]*B[k][j]for k in range(12)),zero)for j in range(9)])
assert len(cco)==66
src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sg=src.gens();vv=sg[:12];sx,sy,stt=sg[12:]
def src_coeff(a):return src.from_dict({(0,)*12+tuple(map(int,e)):c for e,c in a.to_dict().items()})
sub=[sum((src_coeff(co)*vv[free[j]]for j,co in enumerate(row)),src.constant(0))for row in B]
Q=[fmpq_mpoly(s,src).compose(*sub,sx,sy,stt)for s in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];assert len(Q)==15
print('PASS_FRESH_GLOBAL_SPLIT_AND_ORIGINAL_QUADRICS',time.monotonic()-st,flush=True)
# Positive generic upper24 and empty v11 boundary, using literal source minors.
p=inp['prime'];point=inp['point'];gc=nmod_mpoly_ctx.get(tuple('u'+str(j)for j in range(9)),p);u=gc.gens();gz=gc.constant(0)
def ev(a):
 z=0
 for e,c in a.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for j,n in enumerate(e):co=co*pow(point[j],int(n),p)%p
  z=(z+co)%p
 return z
Cg=[[gz]*12 for _ in range(12)]
for co,(i,j)in zip(cco,itertools.combinations(range(12),2)):
 z=sum((ev(a)*b for a,b in zip(co,u)),gz);Cg[i][j]=z;Cg[j][i]=-z
@functools.cache
def gpf(ix):
 if not ix:return gc.constant(1)
 return sum(((-1 if j%2==0 else 1)*Cg[ix[0]][ix[j]]*gpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),gz)
def qgf(q):
 out={}
 for e,c in q.to_dict().items():
  co=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for j in range(3):co=co*pow(point[j],int(e[12+j]),p)%p
  ex=tuple(int(e[k])for k in free);assert sum(ex)==sum(e[:12]);out[ex]=(out.get(ex,0)+co)%p
 return gc.from_dict(out)
Qg=list(map(qgf,Q));allix=list(itertools.combinations(range(12),8));Pfg=[gpf(allix[j])for j in inp['compact_Pf_indices']];assert len(Pfg)==33
s4=[q*u[i]*u[j]for q in Qg for i in range(9)for j in range(i,9)]+Pfg;ds=[q.to_dict()for q in s4]
def mons_deg(n,d):
 out=[]
 for tt in itertools.combinations_with_replacement(range(n),d):
  ex=[0]*9
  for j in tt:ex[j]+=1
  out.append(tuple(ex))
 return out
mons=mons_deg(9,4);rows=inp['M4_minor_rows'];cols=inp['M4_minor_source_columns'];det=int(nmod_mat([[int(ds[j].get(mons[i],0))for j in cols]for i in rows],p).det());assert det==inp['M4_minor_determinant']==550
bu=list(u);bu[8]=gz;bQ=[q.compose(*bu)for q in Qg];bPf=[q.compose(*bu)for q in Pfg];bs=[q*u[i]*u[j]for q in bQ for i in range(8)for j in range(i,8)]+bPf;bd=[q.to_dict()for q in bs];bm=mons_deg(8,4);bc=inp['boundary_minor_source_columns'];bdet=int(nmod_mat([[int(bd[j].get(m,0))for j in bc]for m in bm],p).det());assert bdet==inp['boundary_minor_determinant']==311
print('PASS_COMPACT_UPPER24_AND_EMPTY_INFINITY_POSITIVE_MINORS',det,bdet,time.monotonic()-st,flush=True)
# Literal F6, coordinates A and tangent coordinates V in the rank12 algebra.
def decode(rows):return [(fmpq_mpoly(n,pc),fmpq_mpoly(d,pc))for n,d in rows]
Fc=decode(literal['sextic_coefficients']);Ac=decode(literal['coordinate_coefficients']);Tc=decode(literal['tangent_coefficients']);assert len(Fc)==6 and len(Ac)==len(Tc)==48
for n,d in Fc+Ac+Tc:assert d and ev(d)
def lcd(rows):
 d=one
 for n,e in rows:d=d*(e//d.gcd(e))
 return d/d.leading_coefficient()
Sf=lcd(Fc);Da=lcd(Ac);Dt=lcd(Tc);K=fmpq_mpoly_ctx.get(('h','x','y','t'));h=K.gens()[0];kz=K.constant(0)
def lift(a):return K.from_dict({(0,)+tuple(map(int,e)):c for e,c in a.to_dict().items()})
F=lift(Sf)*h**6+sum((lift(n*(Sf//d))*h**j for j,(n,d)in enumerate(Fc)),kz)
NN=[sum((lift(n*(Da//d))*h**j for j,(n,d)in enumerate(Ac[6*i:6*i+6])),kz)for i in range(8)]+[lift(Da)]
MM=[sum((lift(n*(Dt//d))*h**j for j,(n,d)in enumerate(Tc[6*i:6*i+6])),kz)for i in range(8)]+[kz]
assert Tc[0][0]==Tc[0][1]and all(not n for n,d in Tc[1:6])
@functools.cache
def mon(ex):
 z=K.constant(1)
 for a,n in zip(NN,ex):
  if n:z*=a**n
 return z
@functools.cache
def deriv(ex):
 z=kz
 for i in range(8):
  if ex[i]:
   e=list(ex);e[i]-=1;z+=ex[i]*mon(tuple(e))*MM[i]
 return z
for qi,q in enumerate(Q):
 grouped={}
 for ex,c in q.to_dict().items():
  e=tuple(int(ex[k])for k in free);assert sum(e)==2;pa=(0,)+tuple(int(n)for n in ex[12:]);grouped[e]=grouped.get(e,kz)+K.from_dict({pa:c})
 for label,fn in [('base',mon),('tangent',deriv)]:
  z=sum((co*fn(ex)for ex,co in grouped.items()),kz);quot,rem=divmod(z,F);assert not rem,('quadric',qi,label)
print('PASS_ALL15_QUADRICS_AND15_TANGENT_IDENTITIES_QQ',time.monotonic()-st,flush=True)
# Rank4 from28 literal size6 border Pfaffians and a nonzero pivot norm.
C0=[[kz]*12 for _ in range(12)];C1=[[kz]*12 for _ in range(12)]
for co,(i,j)in zip(cco,itertools.combinations(range(12),2)):
 a=sum((lift(c)*nn for c,nn in zip(co,NN)),kz);b=sum((lift(c)*nn for c,nn in zip(co,MM)),kz);C0[i][j]=a;C0[j][i]=-a;C1[i][j]=b;C1[j][i]=-b
@functools.cache
def pf0(ix):
 if not ix:return K.constant(1)
 if len(ix)==2:return C0[ix[0]][ix[1]]
 return sum(((-1 if j%2==0 else 1)*C0[ix[0]][ix[j]]*pf0(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),kz)
Rp=inp['rank_four_pivot'];Jp=inp['rank_four_complement'];assert Rp==[0,1,2,6]and sorted(Rp+Jp)==list(range(12));ncheck=0
for i,j in itertools.combinations(Jp,2):
 ix=tuple(sorted(Rp+[i,j]));quot,rem=divmod(pf0(ix),F);assert not rem,('rank4 border',ix);ncheck+=1
 if ncheck%7==0:print('PASS_EXACT_RANK4_BORDER_PF6',ncheck,time.monotonic()-st,flush=True)
assert ncheck==28
@functools.cache
def pfdual(ix):
 if not ix:return K.constant(1),kz
 if len(ix)==2:return C0[ix[0]][ix[1]],C1[ix[0]][ix[1]]
 a=b=kz
 for j in range(1,len(ix)):
  sign=-1 if j%2==0 else 1;pa,pb=pfdual(ix[1:j]+ix[j+1:]);ca,cb=C0[ix[0]][ix[j]],C1[ix[0]][ix[j]];a+=sign*ca*pa;b+=sign*(ca*pb+cb*pa)
 return a,b
for z in pfdual(tuple(range(6))):
 quot,rem=divmod(z,F);assert not rem,'P base or epsilon'
print('PASS_EXACT_ORIGINAL_P_ZERO_CONSTANT_AND_EPSILON',time.monotonic()-st,flush=True)
# Positive norm and image determinants use the actual pinned rational functions.
fvals=[ev(n)*pow(ev(d),-1,p)%p for n,d in Fc];avals=[ev(n)*pow(ev(d),-1,p)%p for n,d in Ac];tvals=[ev(n)*pow(ev(d),-1,p)%p for n,d in Tc];gf=nmod_poly(fvals+[1],p);aa=[nmod_poly(avals[6*i:6*i+6],p)for i in range(8)];tt=[nmod_poly(tvals[6*i:6*i+6],p)for i in range(8)];cg=[[nmod_poly([],p)]*12 for _ in range(12)]
for co,(i,j)in zip(cco,itertools.combinations(range(12),2)):
 z=sum((ev(c)*a for c,a in zip(co,aa+[nmod_poly([1],p)])),nmod_poly([],p))%gf;cg[i][j]=z;cg[j][i]=-z
norm=nmod_mat(24,24,p)
for i in range(4):
 for j in range(4):
  for k in range(6):
   z=cg[Rp[i]][Rp[j]]*nmod_poly([0]*k+[1],p)%gf
   for l in range(6):norm[6*i+l,6*j+k]=int(z[l])
normdet=int(norm.det());assert normdet==inp['unit_block_norm_determinant']==375
@functools.cache
def dualmon(ex):
 a,b=nmod_poly([1],p),nmod_poly([],p)
 for i,n in enumerate(ex):
  for j in range(n):a,b=(a*aa[i])%gf,(a*tt[i]+b*aa[i])%gf
 return a,b
ib=inp['image_basis_exponents'];assert len(ib)==12;ic=[]
for ex in ib:
 z=dualmon(tuple(ex));ic.append([int(z[i][j])for i in range(2)for j in range(6)])
imagedet=int(nmod_mat([[ic[j][i]for j in range(12)]for i in range(12)],p).det());assert imagedet==inp['surjectivity_determinant']==405
report={'status':'PASS_CONDITIONAL_GENERIC_FIRST_I_EXHAUSTION_TWELVE_AS_POINTS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','all_original_sources_rebuilt':True,'interpolation_libraries_required':False,'work_files_required':False,'compact_M4_shape':[495,708],'compact_rank_minor_order':471,'compact_rank_minor_determinant':det,'boundary_shape':[330,573],'boundary_minor_order':330,'boundary_minor_determinant':bdet,'generic_compact_affine_length_upper':24,'exact_QQ_base_quadric_identities':15,'exact_QQ_tangent_quadric_identities':15,'exact_QQ_rank_four_border_Pfaffians':28,'unit_rank_four_block_norm_determinant':normdet,'exact_original_P_base_and_epsilon_zero':True,'all_size8_Pfaffians_over_dualnumbers':'Proved abstractly from reduced rank4; each first derivative contains a zero size6 Pfaffian.','constructed_Pzero_quotient_dimension':12,'source_image_surjectivity_determinant':imagedet,'positive_minor_prime':p,'positive_minor_parameter_point':point,'known_Punit_AS_geometric_points':12,'compact_affine_length':24,'localized_necessary_scheme_length':12,'localized_necessary_scheme_geometrically_reduced':True,'conditional_original_candidate_scheme_exhausted':True,'unconditional_offaxis_threeL_necessity':False,'all_closed_parameter_exhaustion':False,'limitations':['Three linear conditions remain assumptions offaxis.','Only geometric generic parameters; no allclosed exhaustion.','Independent audit, novelty and full AS4 classification remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
