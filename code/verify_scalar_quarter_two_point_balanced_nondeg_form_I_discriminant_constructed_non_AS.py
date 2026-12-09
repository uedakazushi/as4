from pathlib import Path
import sys,json,itertools,functools,time,sympy as S,gzip,hashlib
from flint import fmpq_mpoly
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'));from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
ROOT=Path(__file__).resolve().parents[1];SLUG="scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_constructed_non_AS";st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
r,k,sv,fv,x,y,t,hh=S.symbols('rr kk v4 v5 x y t hh');D=json.loads((ROOT/inp['family_input']).read_text());R=inp['simple_model'];read=lambda z:S.sympify(z.replace('^','**'));ss=read(R['s']);ff=read(R['f']);rx=k**4+2/k**2;ry=2*k*k+k**-4;hval=k**-4
assert S.cancel(hval**3-ry*hval**2+rx*hval-1)==0
for q in D['quadrics']:assert S.cancel(read(q).subs({hh:hval,y:ry,t:0,sv:ss,fv:ff},simultaneous=True))==0
assert S.cancel(ss-ss.subs(k,-k))!=0 and ff!=0
sub0={hh:hval,x:rx,y:ry,t:0};den=S.factor(read(D['auxiliary_denominator']).subs(sub0,simultaneous=True));aux=[S.cancel(read(z).subs(sub0,simultaneous=True)/den)for z in D['auxiliary_numerators']];VV=[S.Integer(0)]*12;VV[4]=sv;VV[5]=fv;VV[7]=aux[1];VV[9]=aux[2];VV[1]=2*hval*((ry-2*hval)*sv+aux[0]);VV[3]=(ry-2*hval)*sv-2*aux[0];VV[6]=-aux[0];VV[8]=hval*aux[0];VV[11]=S.Integer(1)
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[read(z).subs(sub0,simultaneous=True)for z in row];VV[j]=S.cancel(-sum(cs[i]*VV[i]for i in range(12)if i!=j)/cs[j])
Vsp=[S.factor(z.subs({sv:ss,fv:ff},simultaneous=True))for z in VV]
assert Vsp==list(map(read,R['original_coordinates']))
K=GaussianMultivariateFunctionField(k);V=list(map(K.from_sympy,Vsp));rx=k**4+2/k**2;ry=2*k*k+k**-4;sub={x:rx,y:ry,t:0};CC=[[K.zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 CC[i][j]=sum((K.from_sympy(S.cancel(read(c).subs(sub,simultaneous=True)))*V[jj]for jj,c in enumerate(row)if c!='0'),K.zero);CC[j][i]=-CC[i][j]
print('RATIONAL_ORIGINAL_C_READY',time.monotonic()-st,flush=True)
@functools.cache
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert P;assert all(not pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2));print('RATIONAL_ORIGINAL_PUNIT_PF_PASS',time.monotonic()-st,flush=True)
Z,O=K.zero,K.one;ii=K.from_sympy(S.I);half=O/2;LL=[[Z]*12 for _ in range(16)]
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,K.from_sympy(rx)),(2,K.from_sympy(ry)/2),(8,K.from_sympy(ry)/2)]]):
 for row,c in terms:LL[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
RR=[[sum((LL[i][j]*CC[j][ell]for j in range(12)),Z)for ell in range(6)]for i in range(16)];rels=[[(i,j,RR[4*i+j][ell])for i in range(4)for j in range(4)if RR[4*i+j][ell]]for ell in range(6)];
lit=json.loads(gzip.decompress((ROOT/inp['growth_coordinates']).read_bytes()));assert len(lit['degree_quotients'])==3
mult={i:{i:K.one}for i in range(4)};dims=[1,4];records=[];negative_control=False
for n,rec in zip(range(2,5),lit['degree_quotients']):
 data={}
 for prefix in range(dims[n-2]):
  for ell,relation in enumerate(rels):
   row={}
   for i,j,coefficient in relation:
    for a,value in mult[4*prefix+i].items():
     key=4*a+j;row[key]=row.get(key,K.zero)+coefficient*value
   data[len(rels)*prefix+ell]={j:v for j,v in row.items()if v}
 assert rec['ncols']==4*dims[n-1];free=rec['free_columns'];width=len(free)
 def value(row):
  a,b,d=row;return GaussianMultivariateFraction(K,fmpq_mpoly(a,K.context),fmpq_mpoly(b,K.context),fmpq_mpoly(d,K.context))
 coord={int(i):{int(j):value(v)for j,v in row.items()}for i,row in rec['coordinates'].items()};assert set(coord)==set(range(rec['ncols']))
 for j,i in enumerate(free):assert coord[i]=={j:K.one}
 for row in data.values():
  acc={}
  for j,v in row.items():
   for a,c in coord[j].items():acc[a]=acc.get(a,K.zero)+v*c
  assert all(not v for v in acc.values()),('ORIGINAL_RELATION_QUOTIENT_MAP_FAILED',n)
  if not negative_control:
   bad=next((j for j in row if coord[j]),None)
   if bad is not None:
    bad_image=dict(acc)
    for a,c in coord[bad].items():bad_image[a]=bad_image.get(a,K.zero)+c
    assert any(bad_image.values());negative_control=True
 mult=coord;dims.append(width);records.append({'degree':n,'surjective_quotient_dimension':width,'all_original_relation_rows_zero':True,'free_coordinate_identity':True});print('PASS_LITERAL_SURJECTIVE_GRADED_QUOTIENT',n,width,time.monotonic()-st,flush=True)
assert dims==[1,4,10,20,37]and negative_control
# Both f signs are related by the actual generator transformation diag(1,-1,1,-1).
chars=[-1,1,-1,1,1,-1,1,-1,1,-1,-1,1];assert len(chars)==12
# This normalized sign vector follows from the literal family coordinates.
for v,raw,ch in zip(Vsp,VV,chars):assert S.cancel(raw.subs({sv:ss,fv:-ff},simultaneous=True)-ch*v)==0

fc=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 minus=sum((K.from_sympy(S.cancel(read(c).subs(sub,simultaneous=True)))*chars[a]*V[a]for a,c in enumerate(row)if c!='0'),K.zero);assert minus==-fc[i]*fc[j]*CC[i][j]
# Four distinct rational points fill the finite complete intersection of two conics.
qs=[S.Poly(S.cancel(read(q).subs({hh:hval,y:ry,t:0},simultaneous=True)),sv,fv)for q in D['quadrics']];lead=S.factor(S.Matrix([[q.coeff_monomial(m)for m in [sv**2,fv**2]]for q in qs]).det());assert lead and all(q.coeff_monomial(sv*fv)==0 for q in qs)
# The double-h part is a projective line, including its point at infinity.
aa=S.Symbol('aa');drx=r*r+2/r;dry=2*r+r**-2;dsub={hh:r,x:drx,y:dry,t:0};dqs=[S.factor(read(q).subs({hh:r,y:dry,t:0},simultaneous=True))for q in D['quadrics']];line=(r**3+1)*sv-r**3
assert S.cancel(dqs[0]-line*((6*r**6-3*r**3-1)*sv-r**3)/(2*r**4))==0
assert S.cancel(dqs[1]-4*sv*(r**3-1)*line)==0
dden=S.factor(read(D['auxiliary_denominator']).subs(dsub,simultaneous=True));daux=[S.cancel(read(z).subs(dsub,simultaneous=True)/dden)for z in D['auxiliary_numerators']];DV=[S.Integer(0)]*12;DV[4]=sv;DV[5]=fv;DV[7]=daux[1];DV[9]=daux[2];DV[1]=2*r*((dry-2*r)*sv+daux[0]);DV[3]=(dry-2*r)*sv-2*daux[0];DV[6]=-daux[0];DV[8]=r*daux[0];DV[11]=S.Integer(1)
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[read(z).subs(dsub,simultaneous=True)for z in row];DV[j]=S.cancel(-sum(cs[i]*DV[i]for i in range(12)if i!=j)/cs[j])
DV=[S.factor(z.subs({sv:r**3/(r**3+1),fv:aa},simultaneous=True))for z in DV];assert all(S.Poly(z,aa).degree()<=1 for z in DV if z!=0);DK=GaussianMultivariateFunctionField(r,aa);DV=list(map(DK.from_sympy,DV));DC={}
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 if j<6:DC[i,j]=sum((DK.from_sympy(S.cancel(read(c).subs({x:drx,y:dry,t:0},simultaneous=True)))*DV[a]for a,c in enumerate(row)if c!='0'),DK.zero)
@functools.cache
def dpf(ix):
 if not ix:return DK.one
 return sum(((-1 if j%2==0 else 1)*DC[ix[0],ix[j]]*dpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),DK.zero)
assert not dpf(tuple(range(6)));print('PASS_ENTIRE_PROJECTIVE_DOUBLE_BRANCH_LINE_PZERO',time.monotonic()-st,flush=True)
report={'status':'PASS_GENERIC_DISCRIMINANT_ALL_CONSTRUCTED_POINTS_NON_AS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'simple_branch_Punit_geometric_points':4,'all_original_border_Pfaffians_zero':True,'simple_branch_A4_lower_bound':37,'surjective_quotient_dimensions':dims,'growth_quotient_records':records,'negative_coordinate_control_rejected':negative_control,'rationalization':'r=k²; k and -k give distinct s; g flips nonzero f','double_branch_entire_projective_line_Pzero_verified':True,'simple_conic_leading_determinant':str(lead),'all_66_original_C_sign_covariance_entries_verified':True,'original_ambient_exhaustion_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
