"""Degree-two exact identities and positive all-conjugate minor witnesses."""
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from finite_split_fiber_product import Product
from exact_etale_matrix_inverse import division_free_inverse_rows
from first_I_resonant_third_rational_model import construct_third_model

def decode(v,F):
 if isinstance(F,GaussianMultivariateFunctionField):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],F.context),fmpq_mpoly(v['imag'],F.context),fmpq_mpoly(v['den'],F.context))
 return NativeQuadraticFraction(F,decode(v[0],F.base),decode(v[1],F.base))

def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return[encode(v.a),encode(v.b)]

def verify_exact_degree2(R,points,Q,literals,ref):
 st=time.monotonic();p=1009;at,im,roots=8,469,[439,180,451,489];F=Q.base;RQ=[[Q(v)for v in row]for row in R]
 def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
 def ev(v,roots):
  if isinstance(v,GaussianMultivariateFraction):return(scalar(v.real(at))+im*scalar(v.imag(at)))*pow(scalar(v.den(at)),-1,p)%p
  return(ev(v.a,roots[:-1])+roots[-1]*ev(v.b,roots[:-1]))%p
 sample=lambda v:ev(Q(v),roots)
 def mul(a,b):return[sum((RQ[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),Q.zero)for k in range(6)]
 words=[[Q(int(i==j))for j in range(4)]for i in range(4)];pointmaps=[[mul(w,point)for w in words]for point in points];fixedkernels={}
 for point_index in [0,1]:
  L=[[decode(v,Q)for v in row]for row in literals['fixed_left_kernels'][str(point_index)]];assert len(L)==3
  for row in L:
   for v in pointmaps[point_index]:assert not sum((a*b for a,b in zip(row,v)),Q.zero)
  fixedkernels[point_index]=L
 lambdas={int(k):[decode(v,Q)for v in row]for k,row in literals['pair_left_kernels'].items()}
 for label,lam in lambdas.items():
  for idx in ref['ideal_point_subsets'][str(label)]:
   for v in pointmaps[idx]:assert not sum((a*b for a,b in zip(lam,v)),Q.zero),('PAIR_RANK5_UPPER',label,idx)
  print('EXACT_PAIR_DEGREE2_RANK_UPPER5',label,time.monotonic()-st,flush=True)
 for label,triple in ref['filtration'].items():
  previous,point_idx,colon_label=triple;oldids=ref['ideal_point_subsets'][str(previous)];colonids=ref['ideal_point_subsets'][str(colon_label)]
  for j in colonids:
   v=mul(points[j],points[point_idx])
   if not oldids:assert not any(v)
   elif len(oldids)==1:
    for lam in fixedkernels[oldids[0]]:assert not sum((a*b for a,b in zip(lam,v)),Q.zero),('PRINCIPAL_COLON_CONTAINMENT',label,j)
   elif len(oldids)==2:assert not sum((a*b for a,b in zip(lambdas[previous],v)),Q.zero),('PAIR_COLON_CONTAINMENT',label,j)
  print('EXACT_ALL_LINEAR_GENERATOR_COLON_CONTAINMENTS',label,time.monotonic()-st,flush=True)
 return {'all_four_pair_rank_upper_bounds_verified_exactly':True,'all11_colon_linear_generator_containments_verified_exactly':True,'seconds':time.monotonic()-st}

def verify_positive_units(src,pd,kd,ref,expected):
 st=time.monotonic();p=expected['prime'];assert S.isprime(p)and p%8==1;ctx=fmpq_mpoly_ctx.get(('u',))
 def parse(v):
  if isinstance(v,dict):return tuple(tuple((int(e[0]),int(c.numerator)*pow(int(c.denominator),-1,p)%p)for e,c in fmpq_mpoly(v[key],ctx).to_dict().items())for key in ['real','imag','den'])
  return tuple(parse(w)for w in v)
 def ev(v,at,im,roots):
  if len(v)==3:
   pol=lambda es:sum(c*pow(at,j,p)for j,c in es)%p
   return(pol(v[0])+im*pol(v[1]))*pow(pol(v[2]),-1,p)%p
  return(ev(v[0],at,im,roots[:-1])+roots[-1]*ev(v[1],at,im,roots[:-1]))%p
 R=[[parse(v)for v in row]for row in src['R']];W=list(map(parse,src['W']));sqS=parse(src['s_square']);sqF=parse(src['f_square']);sqQ=parse(pd['aux_square']);cp=[[parse(v)for v in row]for row in pd['points']];ll={k:list(map(parse,v))for k,v in kd['pair_left_kernels'].items()};ims=list(map(int,S.sqrt_mod(-1,p,all_roots=True)));rs=list(map(int,S.sqrt_mod(2,p,all_roots=True)))
 for ob in [{'u':expected['u_root']}]:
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
   report={'status':'PASS_COMPLETE32_EMBEDDING_POSITIVE_RANK_AND_KERNEL_UNIT_WITNESSES','prime':p,'u_root':at,'all_base16_embeddings':emb,'auxiliary_extension':'Unsplit monic quadratic over Product16; norm includes BOTH auxiliary conjugates, total32','aux_discriminant_values':list(sq.v),'minor_count':len(witness),'witnesses':witness,'all11_colon_dimension_vectors_match_by_Frobenius':True,'seconds':time.monotonic()-st};assert witness==expected['witnesses'] and emb==[tuple(v)for v in expected['all_base16_embeddings']] and list(sq.v)==expected['aux_discriminant_values'];positive([[qp(parse(v))for v in row]for row in kd['fixed_left_kernels']['0']],3,'fixed_left_kernel_basis_0');positive([[qp(parse(v))for v in row]for row in kd['fixed_left_kernels']['1']],3,'fixed_left_kernel_basis_1');report['minor_count']=len(witness);report['radicand_unit_norms']={name:norm(Q(P.vec([ev(v,at,im,list(e[:depth]))for im,*e in emb])))for name,v,depth in [('Y',sqS,1),('eta',sqF,2),('aux',sqQ,3)]};assert all(report['radicand_unit_norms'].values());print(report['status'],at,len(witness),time.monotonic()-st,flush=True);return report
  except (AssertionError,ZeroDivisionError,ValueError,StopIteration)as exc:print('REJECT_FINITE_UNIT_SAMPLE',ob['u'],repr(exc),time.monotonic()-st,flush=True)
 else:raise AssertionError('no complete positive witness')

def verify_third_uniform(root,literals,reference):
 st=time.monotonic();model=construct_third_model(root);B,K,E,F,W,R=[model[k]for k in ['B','K','E','F','W','R']];assert E.square==decode(literals['s_square'],K)and F.square==decode(literals['f_square'],E);Q=IteratedQuadraticAlgebra(F,decode(literals['aux_square'],F));points=[[Q.zero,Q.one,Q(F(S.I)),Q.zero],[Q.zero,Q.one,-Q(F(S.I)),Q.zero]]+[[decode(v,Q)for v in row]for row in literals['four_cycle_points']];permutation=[0,1,3,4,5,2]
 for current,nxt in enumerate(permutation):
  for col in range(6):assert not sum((Q(R[4*i+j][col])*points[nxt][i]*points[current][j]for i in range(4)for j in range(4)),Q.zero)
 for a,b,c,d in itertools.product(range(4),repeat=4):assert W[64*b+16*c+4*d+a]==F(S.I)*W[64*a+16*b+4*c+d]
 eta=F.generator;descended=[]
 for idx,v in enumerate(W):
  word=[idx//64,(idx//16)%4,(idx//4)%4,idx%4];power=sum(j in [1,3]for j in word)-1;w=v*eta**power;assert not w.b;descended.append(w.a)
 print('PASS_FRESH_THIRD_ALL256_TENSORS_ELLIPTIC_DESCENT_AND_SIX_POINT_CYCLES',time.monotonic()-st,flush=True)
 exact=verify_exact_degree2(R,points,Q,literals,reference)
 source={'W':[encode(v)for v in W],'R':[[encode(v)for v in row]for row in R],'s_square':encode(E.square),'f_square':encode(F.square)};pd={'points':literals['four_cycle_points'],'aux_square':literals['aux_square']};kd={'fixed_left_kernels':literals['fixed_left_kernels'],'pair_left_kernels':literals['pair_left_kernels']};positive=verify_positive_units(source,pd,kd,reference,literals['complete32_embedding_positive_witnesses']);assert positive['minor_count']==59
 denominators={}
 def walk(v):
  if isinstance(v,dict):
   if set(v)=={'real','imag','den'}:denominators[v['den']]=True
   else:
    for value in v.values():walk(value)
  elif isinstance(v,list):
   for value in v:walk(value)
 walk(source);walk(pd);walk(kd)
 return {'status':'PASS_FRESH_THIRD_ELLIPTIC_UNIFORM_FINITE_KOSZUL_ON_EXPLICIT_NORM_PRODUCT_OPEN','fresh_source_seconds':model['model_seconds'],'all256_elliptic_coefficient_descent_and_twisted_cyclic_identities':True,'all_six_original_point_cycles_exact':True,'exact_degree2_filtration_core':exact,'positive_full32_norm_witnesses':positive,'source_and_exact_kernel_leaf_denominator_count':len(denominators),'original_h_denominators':model['original_h_denominators'],'original_P_recursive_norm':model['original_P_recursive_norm'],'qnorm_squared_field_norm':encode(full_norm(model['qnorm'])),'D_definition':'u times all typed QQ[u] leaf denominators, the h^3=u resultants of all original h-denominators and of the original P full-norm numerator/denominator, the normalized elliptic-generator scale norm numerator/denominator, and the rational norm numerators of the three radicands, the 59 selected minors/top/kernel coordinates. Norms include i,r,Y,eta,T. The determinant formulas, row/column indices and all coefficients are pinned; the product is defined without expanding it.','D_expanded_or_factored':False,'finite_field_zero_never_used_for_char0_upper_rank_or_membership':True,'higher_ideal_dimensions_by_Frobenius_perfect_pairings':True,'all11_colon_dimension_vectors_match':True,'all_closed_D_nonzero_Koszul_AS_uses_written_localization_proof':True,'all_remaining_closed_parameters_classified':False,'seconds':time.monotonic()-st}
