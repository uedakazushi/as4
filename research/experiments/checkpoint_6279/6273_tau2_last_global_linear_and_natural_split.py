from pathlib import Path
import json,gzip,time,sys,itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField,GaussianFraction
st=time.monotonic();K=GaussianRationalFunctionField(None);z=K.zero;one=K.one;P0=fmpq_poly([]);P1=fmpq_poly([1]);pc=fmpq_mpoly_ctx.get(('k','tau','unused'))
def parse(text):
 p=fmpq_mpoly(text,pc);assert all(e[1:]==(0,0)for e in p.monoms());dd={int(e[0]):c for e,c in p.to_dict().items()};return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
def F(n,d=P1):return GaussianFraction(K,n,P0,d)
def enc(a):assert not a.imag;return {'n':list(map(str,a.real.coeffs())),'d':list(map(str,a.den.coeffs()))}
def rad(p):assert p;return (p//p.gcd(p.derivative()))/(p//p.gcd(p.derivative())).leading_coefficient()
def factors(p):return [{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in p.factor()[1]]
assert json.load(open('work/6269_tau2_last_global_positive.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
assert json.load(open('work/6269_tau2_last_global_negative_control.json'))['status'].startswith('PASS_ACTUAL_')
old=json.load(gzip.open('work/6241_tau2_six_integer_positive.target0.literal.json.gz','rt'));new=json.load(gzip.open('work/6269_tau2_last_global_positive.target0.literal.json.gz','rt'));Dold=parse(old['common_denominator']);Dnew=parse(new['common_denominator']);oldrow=[-parse(t)for t in old['cleared_residual_source_numerators'][-5:]]+[Dold];Gold=oldrow[3];assert Gold
Lold=[F(p,Gold)for p in oldrow];free=[0,1,2,4,5];Lnew=[z]*6;Lnew[3]=one
for j,t in zip(free,new['cleared_residual_source_numerators'][-5:]):Lnew[j]=-F(parse(t),Dnew)
assert Lnew==Lold and all(c.den.degree()==0 for c in Lnew),'PRIMITIVE_LAST_LINEAR_ROW_NOT_GLOBAL_POLYNOMIAL'
Hlast=rad(Gold.gcd(Dnew));print('EXACT_LAST_TWO_CERTIFICATE_GCD',factors(Hlast),'seconds',time.monotonic()-st,flush=True)
source=json.load(open('work/6233_tau2_six_univariate_source.json'));oldctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(6))+('k',));ctx=fmpq_mpoly_ctx.get(tuple('a'+str(i)for i in range(5))+('k',));H=ctx.gens()[:5];kk=ctx.gens()[-1];param=fmpq_mpoly_ctx.get(('k','tau'))
def evparam(text):
 dd={}
 for ex,c in fmpq_mpoly(text,param).to_dict().items():dd[int(ex[0])]=dd.get(int(ex[0]),fmpq(0))+c*2**int(ex[1])
 return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];Pi=[[F(evparam(v['n']),evparam(v['d']))for v in row]for row in plane]
family=json.load(open('work/6251_tau2_global_extra_families.json'))['families'][0]['all_original12_top_coordinates_gaussian_polynomials'];FF=[Pi[j]+[F(fmpq_poly(list(map(fmpq,family[j][q]))))for q in range(2)]for j in range(12)]
DF=P1
for row in FF:
 for v in row:DF=DF//DF.gcd(v.den)*v.den
FF=[[F(v.real*(DF//v.den))for v in row]for row in FF];G=FF[:6]
def groups(text,n,c):
 dd={}
 for ex,co in fmpq_mpoly(text,c).to_dict().items():dd.setdefault(tuple(map(int,ex[:n])),{})[int(ex[n])]=co
 return {e:F(fmpq_poly([d.get(j,0)for j in range(max(d)+1)]))for e,d in dd.items()}
Epolys=[groups(t,6,oldctx)for t in source['original12_scaled_full_kernel_images']];E=[[p.get(tuple(int(j==a)for j in range(6)),z)for a in range(6)]for p in Epolys];d0=E[0][0]
assert d0 and all(E[i][j]==(d0 if i==j else z)for i in range(6)for j in range(6))
for i in range(12):
 for j in range(5):assert sum((E[i][a]*G[a][j]for a in range(6)),z)==d0*FF[i][j],'NATURAL_FIVE_SPACE_NOT_IN_ORIGINAL_SIX_KERNEL'
for j in range(5):assert sum((Lnew[a]*G[a][j]for a in range(6)),z)==z,'NATURAL_FIVE_SPACE_NOT_IN_GLOBAL_LAST_LINEAR_KERNEL'
def determinant(M):
 M=[row[:]for row in M];out=one
 for j in range(len(M)):
  hit=next((i for i in range(j,len(M))if M[i][j]),None)
  if hit is None:return z
  if hit!=j:M[j],M[hit]=M[hit],M[j];out=-out
  pivot=M[j][j];out*=pivot
  for i in range(j+1,len(M)):
   c=M[i][j]/pivot
   for a in range(j+1,len(M)):M[i][a]-=c*M[j][a]
   M[i][j]=z
 return out
det=determinant([G[j]for j in free]);assert det
def emb(p):return ctx.from_dict({(0,)*5+(j,):v for j,v in enumerate(p.coeffs())if v})
images=[sum((emb(v.real/v.den[0])*h for v,h in zip(row,H)),ctx.constant(0))for row in G]
Qpolys=[fmpq_mpoly(t,oldctx).compose(*images,kk)for t in source['quadrics']];Q=list(map(lambda p:groups(str(p),5,ctx),Qpolys));mons=sorted({tuple(w.count(j)for j in range(5))for w in itertools.combinations_with_replacement(range(5),2)});where={m:j for j,m in enumerate(mons)};rows=[[p.get(e,z)for e in mons]for p in Q]
def rref(rows):
 rows=[row[:]for row in rows];T=[[one if i==j else z for j in range(len(rows))]for i in range(len(rows))];rank=0;piv=[]
 for j in range(15):
  hit=next((i for i in range(rank,len(rows))if rows[i][j]),None)
  if hit is None:continue
  rows[rank],rows[hit]=rows[hit],rows[rank];T[rank],T[hit]=T[hit],T[rank];iv=one/rows[rank][j];rows[rank]=[c*iv for c in rows[rank]];T[rank]=[c*iv for c in T[rank]]
  for i in range(len(rows)):
   if i!=rank and rows[i][j]:
    c=rows[i][j];rows[i]=[a-c*b for a,b in zip(rows[i],rows[rank])];T[i]=[a-c*b for a,b in zip(T[i],T[rank])]
  piv.append(j);rank+=1
 return rows[:rank],piv,T[:rank]
R,piv,TT=rref(rows);assert len(piv)==8;memberships=[];unit=DF*det.real*det.den
def mon(i,j):return tuple(int(a==i)+int(a==j)for a in range(5))
targets=[]
for i in range(3):
 for j in range(2):v=[z]*15;v[where[mon(i,3+j)]]=one;targets.append(('cross_'+str(i)+'_'+str(j),v))
v=[z]*15;v[where[mon(3,3)]]=v[where[mon(4,4)]]=one;targets.append(('B0_squared_plus_B1_squared',v))
for name,v in targets:
 rem=v[:];cs=[z]*15
 for row,p,t in zip(R,piv,TT):
  c=rem[p]
  if c:rem=[a-c*b for a,b in zip(rem,row)];cs=[a+c*b for a,b in zip(cs,t)]
 assert not any(rem),('NATURAL_SPLIT_MEMBERSHIP_FAILED',name)
 assert all(sum((cs[j]*rows[j][a]for j in range(15)),z)==v[a]for a in range(15))
 for c in cs:unit=unit//unit.gcd(c.den)*c.den
 memberships.append({'target':name,'original_Q6_coefficients':list(map(enc,cs))})
Hgeom=rad(unit);print('EXACT_NATURAL_SPLIT_GEOMETRY_DOMAIN',factors(Hgeom),'seconds',time.monotonic()-st,flush=True)
out={'status':'PASS_LAST_GLOBAL_PRIMITIVE_LINEAR_GCD_COVER_AND_NATURAL_PLANE_PLUS_GLOBAL_EXTRA_LINE_SPLIT_ON_EXPLICIT_UNITS','global_last_primitive_linear_coefficients_in_six_coordinates':list(map(enc,Lnew)),'old_certificate_scalar_G_h3_coefficient':list(map(str,Gold.coeffs())),'new_certificate_scalar_D_h3_target':list(map(str,Dnew.coeffs())),'two_last_necessity_scalar_gcd_radical':list(map(str,Hlast.coeffs())),'two_last_necessity_scalar_gcd_factors':factors(Hlast),'natural_original12_five_frame':[[enc(v)for v in row]for row in FF],'common_plane_denominator_DF':list(map(str,DF.coeffs())),'natural_five_frame_free_minor':enc(det),'all12_full_six_kernel_frame_identities':True,'all5_global_last_linear_frame_identities':True,'seven_original_Q6_membership_identities':memberships,'geometry_unit_radical':list(map(str,Hgeom.coeffs())),'geometry_unit_factors':factors(Hgeom),'scope':'Necessarylastlinearrow follows atanyclosedκwitholdG ornewD unit; K5NOTrequired. NaturalF5 spansfullLkernel whereverminorunit/oldE6unit. Sixcross+linecirclemembershipforceparentplaneor779globalZ±. Earlierinitial/middle/sourcecontentdomains stillrequired; allτ2exhaustion remainsOPEN.','seconds':time.monotonic()-st}
Path('work/6273_tau2_last_global_linear_and_natural_split.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],flush=True)
