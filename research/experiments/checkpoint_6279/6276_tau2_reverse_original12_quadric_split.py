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
source=json.load(open('work/6207_tau2_univariate_source.json'));oldctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));ctx=fmpq_mpoly_ctx.get(tuple('a'+str(i)for i in range(5))+('k',));H=ctx.gens()[:5];kk=ctx.gens()[-1];param=fmpq_mpoly_ctx.get(('k','tau'))
def evparam(text):
 dd={}
 for ex,c in fmpq_mpoly(text,param).to_dict().items():dd[int(ex[0])]=dd.get(int(ex[0]),fmpq(0))+c*2**int(ex[1])
 return fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)])
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];Pi=[[F(evparam(v['n']),evparam(v['d']))for v in row]for row in plane]
family=json.load(open('work/6251_tau2_global_extra_families.json'))['families'][0]['all_original12_top_coordinates_gaussian_polynomials'];FF=[Pi[j]+[F(fmpq_poly(list(map(fmpq,family[j][q]))))for q in range(2)]for j in range(12)]
DF=P1
for row in FF:
 for v in row:DF=DF//DF.gcd(v.den)*v.den
FF=[[F(v.real*(DF//v.den))for v in row]for row in FF];G=FF;free=[0,1,2,4,5]
def groups(text,n,c):
 dd={}
 for ex,co in fmpq_mpoly(text,c).to_dict().items():dd.setdefault(tuple(map(int,ex[:n])),{})[int(ex[n])]=co
 return {e:F(fmpq_poly([d.get(j,0)for j in range(max(d)+1)]))for e,d in dd.items()}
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
rows=list(reversed(rows));R,piv,TT=rref(rows);assert len(piv)==8;memberships=[];unit=DF*det.real*det.den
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
out={'status':'PASS_NATURAL_PLANE_PLUS_TWO_GLOBAL_EXTRA_FAMILIES_QUADRATIC_EXHAUSTION_FROM_ORIGINAL12_Q_ON_EXPLICIT_GEOMETRY_UNITS','natural_original12_five_frame':[[enc(v)for v in row]for row in FF],'common_plane_denominator_DF':list(map(str,DF.coeffs())),'natural_five_frame_free_minor':enc(det),'original_Q12_order':list(reversed(range(15))),'seven_original_Q12_membership_identities':memberships,'geometry_unit_radical':list(map(str,Hgeom.coeffs())),'geometry_unit_factors':factors(Hgeom),'scope':'NaturalF5 rank5 whereverκ(κ+1)unit. OriginalQ12pulledback contains6cross andcircle onrecordedmembershipdenunitbase, soeveryoriginalcandidate alreadyknowninF5 liesparentplaneor779globalZ±. Linearnecessityallclosednotasserted.','seconds':time.monotonic()-st}
Path('work/6276_tau2_reverse_original12_quadric_split.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],flush=True)
