from pathlib import Path
import sys,json,time,itertools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from finite_split_fiber_product import Product
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from exact_etale_matrix_inverse import division_free_inverse_rows
st=time.monotonic();p=65537;ctx=fmpq_mpoly_ctx.get(('u',));src=json.load(open('work/4999_third_component_elliptic_exact_u_model.json'));pd=json.load(open('work/5013_third_point_exact_source_verified.json'));kd=json.load(open('work/5018_third_component_degree2_filtration_verified.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))
def parse(v):
 if isinstance(v,dict):return tuple(tuple((int(e[0]),int(c.numerator)*pow(int(c.denominator),-1,p)%p)for e,c in fmpq_mpoly(v[key],ctx).to_dict().items())for key in ['real','imag','den'])
 return tuple(parse(w)for w in v)
def ev(v,at,im,roots):
 if len(v)==3:
  pol=lambda es:sum(c*pow(at,j,p)for j,c in es)%p
  return(pol(v[0])+im*pol(v[1]))*pow(pol(v[2]),-1,p)%p
 return(ev(v[0],at,im,roots[:-1])+roots[-1]*ev(v[1],at,im,roots[:-1]))%p
R=[[parse(v)for v in row]for row in src['R']];W=list(map(parse,src['W']));sqS=parse(src['s_square']);sqF=parse(src['f_square']);sqQ=parse(pd['aux_square']);cp=[[parse(v)for v in row]for row in pd['points']];ll={k:list(map(parse,v))for k,v in kd['pair_left_kernels'].items()};ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rs=list(map(int,S.sqrt_mod(2,p,all_roots=True)))
for ob in json.load(open('work/5008_third_point_interpolation_samples.json'))['samples']:
 try:
  at=ob['u'];emb=[]
  for im in ims:
   for rr in rs:
    ys=list(map(int,S.sqrt_mod(ev(sqS,at,im,[rr]),p,all_roots=True)));assert len(ys)==2
    for yy in ys:
     fs=list(map(int,S.sqrt_mod(ev(sqF,at,im,[rr,yy]),p,all_roots=True)));assert len(fs)==2;emb += [(im,rr,yy,ff)for ff in fs]
  assert len(emb)==16;P=Product(p,16)
  def fp(v):return P.vec([ev(v,at,im,[rr,yy,ff])for im,rr,yy,ff in emb])
  sq=fp(sqQ);assert sq.norm();auxroots=list(map(int,S.sqrt_mod(sq.v[0],p,all_roots=True)))
  if len(auxroots)!=2:continue
  tq=auxroots[0];Q=IteratedQuadraticAlgebra(P,sq);one,zero=Q.one,Q.zero;ii=Q(P.vec([im for im,rr,yy,ff in emb]))
  def qp(v):return NativeQuadraticFraction(Q,fp(v[0]),fp(v[1]))
  RP=[[Q(fp(v))for v in row]for row in R];WP=[Q(fp(v))for v in W];points=[[zero,one,ii,zero],[zero,one,-ii,zero]]+[[qp(v)for v in row]for row in cp];lam={k:[qp(v)for v in row]for k,row in ll.items()};witness=[]
  def sample(v):return(v.a.v[0]+tq*v.b.v[0])%p
  def norm(v):return v.norm().norm()
  def select(rows):
   ncols=len(rows[0]);mm=[[sample(v)for v in row]for row in rows];indices=list(range(len(mm)));selected=[];cols=[];rank=0
   for j in range(ncols):
    pos=next((i for i in range(rank,len(mm))if mm[i][j]),None)
    if pos is None:continue
    mm[rank],mm[pos]=mm[pos],mm[rank];indices[rank],indices[pos]=indices[pos],indices[rank];selected.append(indices[rank]);cols.append(j);iv=pow(mm[rank][j],-1,p);mm[rank]=[v*iv%p for v in mm[rank]]
    for i in range(rank+1,len(mm)):
     co=mm[i][j];mm[i]=[(v-co*w)%p for v,w in zip(mm[i],mm[rank])]
    rank+=1
    if rank==len(mm):break
   return selected,cols
  def positive(rows,rank,label):
   rr,cc=select(rows);assert len(rr)==rank,(label,len(rr),rank);minor=[[rows[i][j]for j in cc]for i in rr]
   def unit(n):assert n.norm()
   inverse,det=division_free_inverse_rows(minor,Q,unit);nn=norm(det);assert nn;witness.append({'label':label,'rows':rr,'columns':cc,'full32_norm_mod_p':nn});return nn
  def mul(a,b):return[sum((RP[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),zero)for k in range(6)]
  eye=[[Q(int(i==j))for j in range(4)]for i in range(4)];mp=[[mul(w,point)for w in eye]for point in points]
  for j,point in enumerate(points):
   positive(mp[j],3,'point_left_'+str(j));positive([mul(point,w)for w in eye],3,'point_right_'+str(j))
  for a,b in itertools.combinations(range(6),2):positive([points[a],points[b]],2,'distinct_points_'+str(a)+'_'+str(b))
  for label,ids in ref['ideal_point_subsets'].items():
   if not ids:continue
   positive([points[j]for j in ids],len(ids),'ideal_'+label+'_degree1');positive([v for j in ids for v in mp[j]],3 if len(ids)==1 else 5 if len(ids)==2 else 6,'ideal_'+label+'_degree2')
  positive(RP,6,'source_relation_columns');positive([[WP[64*i+j]for j in range(64)]for i in range(4)],4,'outer_first_flattening');positive([[WP[16*i+j]for j in range(16)]for i in range(16)],6,'outer_second_flattening');word=next(i for i,v in enumerate(WP)if norm(v));witness.append({'label':'outer_top','word':word,'full32_norm_mod_p':norm(WP[word])})
  for label,row in lam.items():
   j=next(j for j,v in enumerate(row)if norm(v));witness.append({'label':'pair_'+label+'_nonzero_kernel','coordinate':j,'full32_norm_mod_p':norm(row[j])})
  hilbert={0:[0]*6}
  for label,ids in ref['ideal_point_subsets'].items():
   n=len(ids)
   if n:hilbert[int(label)]=[0,n,3 if n==1 else 5 if n==2 else 6,3 if n==1 else 4,1,0]
  for label,(old,point,colon)in ref['filtration'].items():assert [[1,4,6,4,1][d]-hilbert[int(label)][d+1]+hilbert[old][d+1]for d in range(5)]==hilbert[colon][:5]
  report={'status':'PASS_COMPLETE32_EMBEDDING_POSITIVE_RANK_AND_KERNEL_UNIT_WITNESSES','prime':p,'u_root':at,'all_base16_embeddings':emb,'auxiliary_extension':'Unsplit monic quadratic over Product16; norm includes BOTH auxiliary conjugates, total32','aux_discriminant_values':list(sq.v),'minor_count':len(witness),'witnesses':witness,'all11_colon_dimension_vectors_match_by_Frobenius':True,'seconds':time.monotonic()-st};Path('work/5020_third_component_full_norm_rank_witnesses_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],at,len(witness),time.monotonic()-st,flush=True);break
 except (AssertionError,ZeroDivisionError,ValueError,StopIteration)as exc:print('REJECT_FINITE_UNIT_SAMPLE',ob['u'],repr(exc),time.monotonic()-st,flush=True)
else:raise AssertionError('no complete positive witness')
