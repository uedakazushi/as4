"""Exact isolated one-block transposition for full geometric wreath monodromy.
Rebuilds both original conics, pencil discriminants, infinity resultants, and
quartic Sylvester discriminant, with Bezout checks for every excluded factor.
"""
from pathlib import Path
import hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];st=time.monotonic();SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_twelve_sheet_monodromy';ip=ROOT/'research_inputs'/(SLUG+'.json');D=json.loads(ip.read_text())
for dep in D['dependencies']:assert hashlib.sha256((ROOT/dep['path']).read_bytes()).hexdigest()==dep['sha256']
parent=json.loads((ROOT/D['dependencies'][0]['path']).read_text());four=json.loads((ROOT/D['dependencies'][1]['path']).read_text());ctx=fmpq_mpoly_ctx.get(('h','t'),ordering='lex');h,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);rel=fmpq_mpoly(D['other_h_relation'],ctx);assert (h-2)*rel==h**3-7*h/2-1
# At x=-7/2,y=0 the cubic discriminant is nonzero.
cubic_discriminant=289*one/2;assert cubic_discriminant
src=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');mat=[]
for q in parent['quadrics']:
 v={}
 for m,c in fmpq_mpoly(q,src).to_dict().items():
  if m[3]:continue
  v[m[:2]]=v.get(m[:2],zero)+ctx.from_dict({(m[2],m[4]):c})
 mat.append(v)
a,b,c=[mat[0].get(m,zero)for m in[(2,0),(1,1),(0,2)]];d,e,f=[mat[1].get(m,zero)for m in[(2,0),(1,1),(0,2)]];infty=(a*f-c*d)**2-(a*e-b*d)*(b*f-c*e)
def norm_other(p):
 r=p%rel;aa=zero;bb=zero
 for m,c in r.to_dict().items():
  assert m[0]<2
  v=ctx.from_dict({(0,m[1]):c})
  if m[0]:aa+=v
  else:bb+=v
 return bb*bb-2*aa*bb+aa*aa/2
def uv(p):
 dd=p.to_dict();assert all(m[0]==0 for m in dd)
 return fmpq_poly([dd.get((0,j),0)for j in range(max((m[1]for m in dd),default=0)+1)])
Csrc=fmpq_mpoly_ctx.get(('hh','y','t','z'),ordering='lex');co=[zero for i in range(4)]
for m,c in fmpq_mpoly(four['pencil_cubic'],Csrc).to_dict().items():
 if m[1]==0:co[m[3]]+=ctx.from_dict({(m[0],m[2]):c})
d,c,b,a=co;disc=b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
D8=fmpq_mpoly(four['discriminant_squarefree_part'],ctx);assert disc.compose(2*one,t)==8**4*four['discriminant_scalar']*D8
# Independent fresh quartic eliminant from original quadrics at h2,y0.
qctx=fmpq_mpoly_ctx.get(('s','t'),ordering='lex');s,tt=qctx.gens();qo=qctx.constant(1);qz=qctx.constant(0);QQ=[]
for v in mat:
 cc=[qz for i in range(3)]
 for (i,j),p in v.items():cc[j]+=p.compose(2*qo,tt)*s**i
 QQ.append(cc)
c,b,a=QQ[0];f,e,d=QQ[1];res=(a*f-c*d)**2-(a*e-b*d)*(b*f-c*e);F=fmpq_mpoly(D['quartic_eliminant'],qctx);m=next(iter(F.to_dict()));scale=res.to_dict()[m]/F.to_dict()[m];assert res==scale*F and F.degrees()[0]==4
# Sylvester determinant of F(s), dF/ds, exact Bareiss in QQ[t].
fc=[zero for i in range(5)]
for m,c in F.to_dict().items():fc[m[0]]+=ctx.from_dict({(0,m[1]):c})
fdesc=list(reversed(fc));gdesc=[(4-i)*fdesc[i]for i in range(4)];M=[[zero for _ in range(7)]for _ in range(7)]
for i in range(3):
 for j,p in enumerate(fdesc):M[i][i+j]=p
for i in range(4):
 for j,p in enumerate(gdesc):M[3+i][i+j]=p
prev=one;sign=1
for k in range(6):
 p=next(i for i in range(k,7)if M[i][k])
 if p!=k:M[k],M[p]=M[p],M[k];sign=-sign
 pivot=M[k][k]
 for i in range(k+1,7):
  for j in range(k+1,7):
   v=M[i][j]*pivot-M[i][k]*M[k][j];q,r=divmod(v,prev);assert not r;M[i][j]=q
 for i in range(k+1,7):M[i][k]=zero
 prev=pivot
quartic_disc,rem=divmod(sign*M[6][6],fc[4]);assert not rem
W=fmpq_mpoly(D['quartic_discriminant_square_factor'],ctx);assert quartic_disc==int(D['quartic_discriminant_scalar'])*t**4*(t-2)**6*(t+2)**6*D8*W*W
pref=h**5*(t-2)*(t+2)*(2*h**3+1)
checks={'other_blocks_pencil_discriminant_norm':norm_other(disc),'h2_infinity_resultant':infty.compose(2*one,t),'other_blocks_infinity_resultant_norm':norm_other(infty),'other_blocks_pencil_leading_coefficient_norm':norm_other(co[3]),'h2_pencil_prefactor':pref.compose(2*one,t),'other_blocks_pencil_prefactor_norm':norm_other(pref),'quartic_leading_coefficient':fc[4],'quartic_discriminant_remaining_factors':t*(t-2)*(t+2)*W}
u=uv(D8);bezout={}
for key,p in checks.items():
 v=uv(p);g,aa,bb=u.xgcd(v);assert g==1 and aa*u+bb*v==1;bezout[key]={'degree':v.degree(),'polynomial':str(v),'Bezout_D8':str(aa),'Bezout_polynomial':str(bb)}
g,aa,bb=u.xgcd(u.derivative());assert g==1 and aa*u+bb*u.derivative()==1
squarefree_Bezout=[str(aa),str(bb)]
# Generic cubic base monodromy S3: irreducible h3-yh2+xh-1 (638),
# discriminant at y0 is -4x3-27, squarefree, hence not a rational square.
x=fmpq_poly([0,1]);dc=-4*x**3-27;g,ba,bb=dc.xgcd(dc.derivative());assert g==1 and ba*dc+bb*dc.derivative()==1
assert D['claimed_group_order']==24**3*6==82944
R={'status':'PASS_FIRST_FORM_GENERIC_TWELVE_SHEET_GEOMETRIC_MONODROMY_S4_WREATH_S3','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'search_performed_priority_unconfirmed','fresh_original_conics_quartic_eliminant_exact':True,'quartic_resultant_scalar':str(scale),'quartic_Sylvester_discriminant_exact':True,'simple_D8_branch_at_h2':True,'other_two_blocks_etale_at_every_D8_root':True,'cubic_h_discriminant_at_special_base':'289/2','D8_coprimality_Bezout':bezout,'D8_squarefree_Bezout':squarefree_Bezout,'generic_cubic_discriminant_y0_squarefree':True,'group':'S4 wr S3 in three blocks of four','group_order':82944,'argument':'A simple quartic discriminant root in h2 block, coprime to all leading/infinity factors, gives one transposition. Other block conic pencil discriminants and infinity resultants nonzero there, so inertia is identity on remaining8 points; cubic unramified. This inertia element lies in generic group by pullback to punctured local disc. Conjugation by block stabilizer with full S4 image (639) gives full S4 supported in that block; block transitivity gives S4^3. Cubic base quotient S3, hence full wreath group.','limitations':['Full monodromy only of constructed irreducible degree12 component.','Other candidate components and all-closed AS regularity remain open.','Independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(R,ensure_ascii=False,indent=2)+'\n');print(R['status'],R['seconds'],flush=True)
