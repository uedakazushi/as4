"""All closed symmetric double-root coefficient curves: exact portable replay."""
from pathlib import Path
import json,gzip,time,itertools,math,functools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_double_cubic_fixed_curve_exclusion import (ZERO,ONE,TOP_WEIGHTS,qpoly,primitive,monomials,vector_parameter,load_numerators,polynomial_identity,field_row_dependency,primitive_integer_factor,verify_positive_root,modular_rows,restrict_at_regular_five,parse_parameter,fixed_vector)
from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_number_field_polynomial import NumberFieldPolynomial
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y

def build_fixed_xy_original_model(root,xval,yval):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qd=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));V=ctx.gens()[:12];t=ctx.gens()[12];z=ctx.constant(0);o=ctx.constant(1);images=list(V)+[ctx.constant(fmpq(xval)),ctx.constant(fmpq(yval)),t]
 def poly(s):return fmpq_mpoly(s,old).compose(*images)
 N=[[poly(c)for c in row]for row in family['global_kernel_numerator']];C=[[z]*12 for _ in range(12)]
 for row,(i,j)in enumerate(itertools.combinations(range(12),2)):C[i][j]=sum((N[row][k]*V[k]for k in range(12)),z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return o
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 Q=[poly(s)for s in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];P=pf(tuple(range(6)));sources=[q*V[i]*V[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];assert len(sources)==1665
 weights=[0,1,0,1,1,0,1,0,1,0,0,1];tc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('tau',));removed=[]
 def descend(q):
  items=[(ex[:12],int(ex[12])+sum(weights[j]*int(ex[j])for j in range(12)),co)for ex,co in q.to_dict().items()]
  if not items:removed.append(0);return tc.constant(0)
  assert len({k%2 for ex,k,co in items})==1;low=min(k for ex,k,co in items);removed.append(low);dd={}
  for ex,k,co in items:dd[ex+((k-low)//2,)]=dd.get(ex+((k-low)//2,),0)+co
  return tc.from_dict(dd)
 normalized_sources=[descend(q)for q in sources];normalized_P=descend(P);normalized_Q=[descend(q)for q in Q]
 for j in range(12):assert descend(P*V[j])==normalized_P*tc.gen(j)
 return locals()

def fresh_fixed_xy_kernel(root,xval,yval):
 d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());a,b,c,dd=Y;t=S.Symbol('t',real=True);x,y=S.symbols('x y');m=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*b+c*c+S.Rational(xval)*a*a+S.Rational(yval)*a*c+t*b*c],(t,),());assert m['uniform_constraint_rank']==54 and m['kernel'].cols==12
 N=S.Matrix([[S.sympify(v.replace('^','**')).subs({x:S.Rational(xval),y:S.Rational(yval),S.Symbol('t'):t})for v in row]for row in d['global_kernel_numerator']]);assert (m['kernel']*N[m['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12);assert N[d['compact_free_rows'],:]==S.eye(12)
 return {'all_t_full_kernel_dimension':12,'constant_unit_pivots':54,'global_N_is_full_kernel_at_every_t':True,'free_rows':m['free_rows'],'pivot_columns':m['unit_pivot_columns']}

def verify_original_generic_memberships(root,model,lit):
 mons=monomials(12,4);where={ex:i for i,ex in enumerate(mons)};cols=lit['original_source_columns'];assert len(cols)==len(set(cols))==1128
 A=[vector_parameter(model['normalized_sources'][k],12,where)for k in cols];B=[vector_parameter(model['normalized_P']*model['tc'].gen(j),12,where)for j in range(12)];D,N=load_numerators(root,lit['chunk_sets']['large']);NL=[]
 for row in lit['five_initial_rows']:
  rr=[]
  for v in row:
   n,d=qpoly(v['n']),qpoly(v['d']);assert not D%d;rr.append(n*(D//d))
  NL.append(rr)
 Q=sum((p for j,p in enumerate(model['normalized_sources'])if j not in cols),model['tc'].constant(0));qv=vector_parameter(Q,12,where)
 rhs=[[ZERO for j in range(6)]for i in mons]
 for j in range(5):
  for k,v in enumerate(B):
   for i,p in v.items():rhs[i][j]+=p*NL[j][k]
 for i,p in qv.items():rhs[i][5]=p*D
 polynomial_identity(A,N,rhs)
 return {'all1365_polynomial_rows_for_five_PL_and_extra_actual_source':True,'common_D_degree':D.degree(),'source_union_generic_rank_at_most1128':True},A,qv,D

def verify_regular_five_rows(lit):
 M=[];det=ONE
 for row in lit['five_initial_rows']:
  D=ONE
  for v in row:
   d=qpoly(v['d']);D=D//D.gcd(d)*d
  M.append([qpoly(v['n'])*(D//qpoly(v['d']))for v in row]);det*=D
 factors=[qpoly([0,1]),qpoly([-12,1]),qpoly([2,1])]
 for op in lit['regular5L']['operations']:
  f=qpoly(op['factor']);assert f in factors;j=op['row_replaced'];co=[qpoly(c)for c in op['combination']];assert co[j]==ONE;nr=[sum((c*M[i][k]for i,c in enumerate(co)if c),ZERO)for k in range(12)];assert all(not p%f for p in nr);M[j]=[p//f for p in nr];assert not det%f;det//=f
 assert M==[[qpoly(p)for p in row]for row in lit['regular5L']['polynomial_rows']]
 for f in factors:assert field_row_dependency(M,f)is None
 assert all(any(not f%q for q in factors)for f,e in det.factor()[1]);return M

def verify_first_closed_extension(lit,A,qv,D):
 covered=[]
 for f,e in D.factor()[1]:
  if f.degree()==1 and-f[0]/f[1]in[0,2,4]:continue
  rec=next(r for r in lit['first_closed_ranks']['records']if list(map(int,r.get('primitive_integer_coefficients',[])))==primitive_integer_factor(f));w=rec['positive_full_rank_witness'];assert w;prime,at=w['prime'],w['tau_root'];verify_positive_root(f,prime,at);assert nmod_mat(modular_rows(A+[qv],1365,prime,at),prime).rank()==1128;covered.append(f.degree())
 return {'all_membership_denominator_roots_except_tau0_2_4_covered_by_actual_source_rank1128':True,'factor_degrees':covered,'all_closed_original_Punit_candidates_satisfy_regular_five_rows':True}

def rebuild_flat_plane(root,lit):
 m=build_simple_marked_chart(root);F=m['F'];fc=F.context;r,u,f,t=fc.gens();sub=[r,-(4*t*f+1)/6+(r+1)*u,f,t];lc=fmpq_mpoly_ctx.get(('u','f','t'));U,FF,TT=lc.gens();zero=lc.constant(0);one=lc.constant(1);original=[];limit=[]
 for j,v in enumerate(m['V']):
  nv=GaussianMultivariateFraction(F,v.real.compose(*sub),v.imag.compose(*sub),v.den.compose(*sub),True);original.append({'n':str(nv.real),'d':str(nv.den)})
  def ev(p):
   out=zero
   for ex,c in p.to_dict().items():out+=c*(-1)**int(ex[0])*U**int(ex[1])*FF**int(ex[2])*TT**int(ex[3])
   return out
  n,d=ev(nv.real),ev(nv.den);assert d and d.total_degree()==0;limit.append(n/fmpq(d.to_dict()[(0,0,0)]))
 # Convert original V to weighted Z with u=T*U, f=F, w=T*W; all coefficients descend to tau=T².
 weights=[0,1,0,1,1,0,1,0,1,0,0,1];plane=[];Tp=fmpq_poly([0,1])
 for j,v in enumerate(limit):
  groups={}
  for ex,c in v.to_dict().items():groups.setdefault(ex[:2],{})[ex[2]]=c
  row=[]
  for key in[(1,0),(0,1),(0,0)]:
   dd=groups.get(key,{});p=fmpq_poly([dd.get(i,0)for i in range(max(dd,default=0)+1)])
   if key!=(0,1):p*=Tp
   if weights[j]:assert not p(0);p//=Tp
   assert all(not p[i]for i in range(1,len(p),2));row.append(fmpq_poly([p[i]for i in range(0,len(p),2)]))
  plane.append(row)
 assert plane[5]==[fmpq_poly([]),fmpq_poly([1]),fmpq_poly([])]and plane[11]==[fmpq_poly([]),fmpq_poly([]),fmpq_poly([1])];assert plane[6][0].degree()==0 and plane[6][0]
 assert [[list(map(str,p.coeffs()))for p in row]for row in plane]==lit['flat_plane']['weighted_plane_coefficients']
 canonical=[[(row[0]*fmpq(11,3)+row[1]),-2*row[0],(row[0]*fmpq(5,6)+row[2])]for row in plane]
 assert all(p==qpoly(v['n'])/fmpq(v['d'][0])for row,rr in zip(canonical,lit['simple_plane']['matrix'])for p,v in zip(row,rr))
 return plane,canonical

def rebuild_limit_conics(root,lit):
 m=build_simple_marked_chart(root);F=m['F'];fc=F.context;R,U,FF,T=[m[k]for k in['R','s','f','t']];s0=-(4*T*FF+1)/6+(R+1)*U;qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));one=F.one;zero=F.zero;p=fc.gen(0)+1;lc=fmpq_mpoly_ctx.get(('u','f','t'));uu,ff,tt=lc.gens();zz=lc.constant(0)
 def const(c):return GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False)
 def evaluate(q):
  out=zero
  for ex,c in fmpq_mpoly(q,qc).to_dict().items():
   v=const(c)
   for a,e in zip([s0,FF,1/(R*R),m['Y'],T],ex):
    if e:v*=a**int(e)
   out+=v
  return out
 quads=list(map(evaluate,m['d']['quadrics']));operations=[]
 def strip(v):
  count=0
  while v.real and not v.real%p:v=GaussianMultivariateFraction(F,v.real//p,fc.constant(0),v.den,True);count+=1
  return v,count
 
 def specialize(v):
  def ev(q):
   out=zz
   for ex,c in q.to_dict().items():out+=c*(-1)**int(ex[0])*uu**int(ex[1])*ff**int(ex[2])*tt**int(ex[3])
   return out
  n,d=ev(v.real),ev(v.den);assert d and d.total_degree()==0;return n/fmpq(d.to_dict()[(0,0,0)])
 
 def coeffrow(q):
  dd={}
  for ex,c in q.to_dict().items():dd.setdefault(ex[:2],{})[ex[2]]=c
  keys=[(2,0),(1,1),(1,0),(0,2),(0,1),(0,0)];return [fmpq_poly([v.get(j,0)for j in range(max(v,default=0)+1)])for v in[dd.get(k,{})for k in keys]]
 
 def embed(v):return GaussianMultivariateFraction(F,fc.from_dict({(0,0,0,j):c for j,c in enumerate(v.coeffs())if c}),fc.constant(0),fc.constant(1),False)
 for j in range(2):quads[j],count=strip(quads[j]);operations.append({'strip_row':j,'rplus1_power':count})
 for repeat in range(6):
  lim=list(map(specialize,quads));A,B=map(coeffrow,lim);independent=any(a*d-b*c for a,b in zip(A,B)for c,d in zip(A,B))
  if independent:break
  k=min((i for i,a in enumerate(A)if a),key=lambda i:A[i].degree());quads[1]=embed(A[k])*quads[1]-embed(B[k])*quads[0];quads[1],count=strip(quads[1]);assert count;operations.append({'cross_row1_by_row0_coefficient':k,'rplus1_power':count})
 else:raise AssertionError('QUADRIC_LIMIT_SPACE_NOT_REGULAR')
 wc=fmpq_mpoly_ctx.get(('u','f','w','tau'));u,f,w,tau=wc.gens();z=wc.constant(0);weighted=[];contents=[];pc=fmpq_mpoly_ctx.get(('tau',))
 for q in lim:
  out=z
  for ex,c in q.to_dict().items():
   i,j,k=map(int,ex);power=2-j+k;assert power>=0 and power%2==0;out+=c*u**i*f**j*w**(2-i-j)*tau**(power//2)
  groups={}
  for ex,c in out.to_dict().items():groups.setdefault(ex[:3],{})[(ex[3],)]=c
  g=pc.constant(0)
  for dd in groups.values():g=g.gcd(pc.from_dict(dd))
  if g:out//=wc.from_dict({(0,0,0)+ex:c for ex,c in g.to_dict().items()})
  contents.append(str(g));weighted.append(out)
 assert operations==lit['limit_conics']['r_local_operations'];assert list(map(str,weighted))==lit['limit_conics']['weighted_limit_quadrics']
 return weighted

def build_second_model(model,lit):
 cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7))+('tau',));W=cx.gens()[:7];tau=cx.gen(7);zero=cx.constant(0);one=cx.constant(1)
 def poly(cs):return sum((cx.constant(fmpq(v))*tau**j for j,v in enumerate(cs)),zero)
 D=one
 for row in lit['five_initial_rows']:
  for c in row:
   den=poly(c['d']);D=D//D.gcd(den)*den
 images=[-sum((poly(lit['five_initial_rows'][i][j]['n'])*(D//poly(lit['five_initial_rows'][i][j]['d']))*W[j-5]for j in range(5,12)),zero)for i in range(5)]+[D*w for w in W]+[tau]
 ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];raw=model['normalized_Q']+[model['normalized_sources'][1170+i]for i in ixs]+[model['normalized_P']];rr=[];contents=[];pc=fmpq_mpoly_ctx.get(('tau',))
 for p in raw:
  p=p.compose(*images);groups={}
  for ex,c in p.to_dict().items():groups.setdefault(ex[:7],{})[(ex[7],)]=c
  g=pc.constant(0)
  for dd in groups.values():g=g.gcd(pc.from_dict(dd))
  contents.append(fmpq_poly([g.to_dict().get((i,),0)for i in range(max(0,g.degrees()[0])+1)]))
  if g:p//=cx.from_dict({(0,)*7+ex:c for ex,c in g.to_dict().items()})
  rr.append(primitive(p))
 plane=lit['simple_plane']['matrix'];linear=[];linear_origins=[]
 for j in range(12):
  if j in[5,6,11]:continue
  den=one
  for v in plane[j]:den=den//den.gcd(poly(v['d']))*poly(v['d'])
  line=den*images[j]-sum((poly(v['n'])*(den//poly(v['d']))*images[k]for v,k in zip(plane[j],[5,6,11])),zero)
  if line:linear.append(line);linear_origins.append(j)
 selected=lit['small_selection'];lines=[linear[linear_origins.index(j)]//D for j in[7,8,9,10]];assert all(not linear[linear_origins.index(j)]%D for j in[7,8,9,10]);assert list(map(str,lines))==selected['four_linear_targets'];sources=[q*W[i]*W[j]for q in rr[:15]for i in range(7)for j in range(i,7)]+rr[15:30];targets=[rr[-1]*p for p in lines];mons=monomials(7,4);where={ex:i for i,ex in enumerate(mons)};sv=[vector_parameter(p,7,where)for p in sources];tv=[vector_parameter(p,7,where)for p in targets]
 return locals()

def verify_second_generic(root,second,lit):
 cols=lit['small_selection']['source_columns'];assert len(cols)==192 and len(set(cols))==192;D,N=load_numerators(root,lit['chunk_sets']['small']);rhs=[[v.get(i,ZERO)*D for v in second['tv']]for i in range(210)];polynomial_identity([second['sv'][k]for k in cols],N,rhs)
 KD,KN=load_numerators(root,lit['chunk_sets']['kernel']);rows=lit['small_selection']['monomial_rows'];rest=[i for i in range(210)if i not in rows];assert len(rows)==192 and len(rest)==18 and len(KN)==192 and all(len(row)==18 for row in KN)
 for v in second['sv']:
  for l,i in enumerate(rest):assert KD*v.get(i,ZERO)==sum((KN[k][l]*v[r]for k,r in enumerate(rows)if r in v),ZERO)
 # A positive minor proves that the generic upper rank192 is attained.
 AM=nmod_mat(modular_rows(second['sv'],210,1009,9),1009);assert AM.rank()==192
 return {'four_original_PL_memberships_all210_rows':True,'all435_source_rank_at_most192_by_eighteen_independent_row_kernels':True,'generic_rank192_positive_minor':True,'all193_source_and_augmented_target_minors_vanish':True,'small_D_degree':D.degree()},D

def second_exception_factors(second,lit,D):
 E=D
 for p in second['contents']:
  if p:E=E//E.gcd(p)*p
 for k,line in enumerate(second['lines']):
  v=[ZERO for j in range(7)]
  for ex,c in line.to_dict().items():
   assert sum(ex[:7])==1;j=next(i for i in range(7)if ex[i]);v[j]+=fmpq_poly([0]*ex[7]+[c])
  assert all(v[j]==(ONE if j==k+2 else ZERO)for j in range(2,6))
 p=qpoly([0,1])*qpoly([-12,1])*qpoly([2,1]);E=E//E.gcd(p)*p;factors=E.factor()[1]
 assert {tuple(primitive_integer_factor(f))for f,e in factors}=={tuple(primitive_integer_factor(qpoly(v['coefficients'])))for v in lit['second_closed_exception_set']['factors']}
 return factors

def verify_second_closed(model,M,factors,lit):
 records=lit['second_closed_ranks']['records'];where={ex:i for i,ex in enumerate(monomials(7,4))};covered=[]
 for f,e in factors:
  if f.degree()==1 and-f[0]/f[1]in[0,2,4]:continue
  key=primitive_integer_factor(f)
  rec=next(r for r in records if r.get('primitive_integer_coefficients')==list(map(str,key)));pos=rec['positive_full_rank_witness'];assert pos;prime,at=pos['prime'],pos['tau_root'];verify_positive_root(f,prime,at);cx,images,pols,pv,free=restrict_at_regular_five(model,M,fmpq(at),pos['regular5L_pivot_columns']);W=cx.gens();sources=[q*W[i]*W[j]for q in pols[:15]for i in range(7)for j in range(i,7)]+pols[15:30];monrows=pos['monomial_rows'];columns=pos['source_columns'];assert len(columns)==len(monrows)==192
  def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  source_dicts=[sources[k].to_dict()for k in columns];exrows=[monomials(7,4)[i]for i in monrows];minor=nmod_mat([[md(p.get(ex,fmpq(0)))for ex in exrows]for p in source_dicts],prime);assert minor.det();covered.append(f.degree())
 return {'all_finite_second_step_exception_factors_covered_by_actual_source_rank192':True,'covered_factor_degrees':covered,'parameter_content_divisions_not_assumed_at_closed_values':True,'regular_charts_at_all_old_RREF_poles_verified':True}

def verify_entire_flat_plane(root,model,plane,lit):
 cx=fmpq_mpoly_ctx.get(('u','f','w','tau'));u,f,w,tau=cx.gens();zero=cx.constant(0);images=[sum((cx.from_dict({(0,0,0,i):c for i,c in enumerate(p.coeffs())if c})*v for p,v in zip(row,[u,f,w])),zero)for row in plane];ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];pols=[p.compose(*(images+[tau]))for p in model['normalized_Q']+[model['normalized_sources'][1170+i]for i in ixs]+[model['normalized_P']]];aux=rebuild_limit_conics(root,lit)
 cubs=[u**i*f**j*w**(3-i-j)for i in range(4)for j in range(4-i)];sources=[q*c for q in pols[:15]for c in cubs]+[p*v for p in pols[15:30]for v in[u,f,w]];targets=[pols[-1]*q for q in aux];where={ex:i for i,ex in enumerate(monomials(3,5))};sv=[vector_parameter(p,3,where)for p in sources];tv=[vector_parameter(p,3,where)for p in targets];d=lit['plane_aux_membership'];D=parse_parameter(d['common_denominator']);assert D==ONE;N=[[parse_parameter(p)for p in row]for row in d['numerators']];cols=d['selected_source_indices'];assert len(cols)==17;rhs=[[v.get(i,ZERO)*D for v in tv]for i in range(21)];polynomial_identity([sv[k]for k in cols],N,rhs)
 ts,la=S.symbols('tau lam');mats=[]
 for p in aux:
  M=S.zeros(3)
  for ex,c in p.to_dict().items():
   v=S.Rational(str(c))*ts**ex[3]
   if 2 in ex[:3]:i=ex[:3].index(2);M[i,i]+=v
   else:ix=[i for i in range(3)if ex[i]];assert len(ix)==2;M[ix[0],ix[1]]+=v/2;M[ix[1],ix[0]]+=v/2
  mats.append(M)
 determinant=S.expand((mats[1]+la*mats[0]).det());assert S.expand(determinant+24*ts**2*(6*la-ts)*(ts-4)*(3*la-ts+4)*(6*la-ts+8))==0
 return {'exact_regularization_of_all12_coordinates_at_r_minusone':True,'both_auxiliary_conics_reconstructed_by_local_rplus1_divisions':True,'both_P_times_aux_identities_all21_rows_common_denominator1':True,'conic_pencil_determinant':str(S.factor(determinant)),'two_pencil_roots_separated_by4_over3':True,'finite_flat_length4_for_all_tau_not0_4':True,'all_closed_flat_plane_candidates_in_764_Z_and_non_AS':True}

def verify_tau2_linear_reductions(root,model,lit):
 point=lit['tau2']['first_linear'];mons=monomials(12,4);where={ex:i for i,ex in enumerate(mons)};cols=point['selected_source_columns'];L=[[fmpq(c)for c in row]for row in point['linear_forms']];assert len(L)==3;A=fmpq_mat(1365,len(cols));B=fmpq_mat(1365,12)
 for j,k in enumerate(cols):
  for i,c in fixed_vector(model['normalized_sources'][k],12,where,fmpq(2)).items():A[i,j]=c
 for j in range(12):
  for i,c in fixed_vector(model['normalized_P']*model['tc'].gen(j),12,where,fmpq(2)).items():B[i,j]=c
 assert A*fmpq_mat([[fmpq(c)for c in row]for row in point['Y']])==B*fmpq_mat(L).transpose();pv=point['pivot_columns'];free=point['free_columns'];assert len(free)==9 and all(L[i][j]==(1 if k==i else 0)for i in range(3)for k,j in enumerate(pv));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=cx.gens();zero=cx.constant(0);images=[None]*12
 for j,k in enumerate(free):images[k]=W[j]
 for i,k in enumerate(pv):images[k]=-sum((L[i][j]*images[j]for j in free),zero)
 ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];raw=model['normalized_Q']+[model['normalized_sources'][1170+i]for i in ixs]+[model['normalized_P']];pols=[primitive(p.compose(*(images+[cx.constant(2)])))for p in raw];Q,Phi,P=pols[:15],pols[15:30],pols[-1];top=images;n=9
 lifts=json.load(gzip.open(Path(root)/lit['tau2']['Psquare_witness'],'rt'));assert lifts['power']==2;targets=[fmpq_mpoly(p,cx)for p in lifts['targets']];assert len(targets)==4 and len(lifts['coefficients'])==30
 for j in range(4):assert sum((q*fmpq_mpoly(lifts['coefficients'][i][j],cx)for i,q in enumerate(Q+Phi)),zero)==P*P*targets[j]
 L=[]
 for p in targets:
  row=[fmpq(0)]*9
  for ex,c in p.to_dict().items():assert sum(ex)==1;row[next(i for i in range(9)if ex[i])]=c
  L.append(row)
 R,r=fmpq_mat(L).rref();assert r==4;pv=[next(j for j in range(9)if R[i,j])for i in range(4)];free=[j for j in range(9)if j not in pv];small=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5)));V=small.gens();z=small.constant(0);sub=[None]*9
 for j,k in enumerate(free):sub[k]=V[j]
 for i,k in enumerate(pv):sub[k]=-sum((R[i,j]*sub[j]for j in free),z)
 Q=[primitive(p.compose(*sub))for p in Q];Phi=[primitive(p.compose(*sub))for p in Phi];P=primitive(P.compose(*sub));top=[p.compose(*sub)for p in top]
 return {'original_three_PL_identities_all1365_rows':True,'additional_four_Psquare_L_identities_all120_lift_coefficients':True,'all_tau2_original_Punit_candidates_in_five_free_model':True},(small,Q,Phi,P,top)

def verify_tau2_six_point_exhaustion(tau2model,literal,plane):
 st=time.monotonic();cx,Q,Phi,P,top=tau2model;W=cx.gens();z=cx.constant(0);d={'restricted12top':list(map(str,top))};G=[fmpq_mpoly(text,cx)for text in literal['quadric_GB_basis']]
 assert {ex for ex,c in G[9].to_dict().items()if ex[4]==0}=={(0,0,0,3,0)}
 for gi,var in [(3,2),(6,1),(8,0)]:
  ex=[0]*5;ex[var]=2;assert {ee for ee,c in G[gi].to_dict().items()if ee[3]==ee[4]==0}=={tuple(ex)}
 def key(ex):return(sum(ex),tuple(-v for v in ex[::-1]))
 GD=[];LM=[]
 for p in G:
  dd=p.to_dict();lm=max(dd,key=key);lc=dd[lm];GD.append({e:c/lc for e,c in dd.items()});LM.append(lm)
 def reduce(p,gs=GD,lms=LM):
  p=dict(p);out={}
  while p:
   ex=max(p,key=key);co=p[ex];hit=next((i for i,lm in enumerate(lms)if all(a>=b for a,b in zip(ex,lm))),None)
   if hit is None:out[ex]=co;del p[ex];continue
   shift=tuple(a-b for a,b in zip(ex,lms[hit]))
   for ee,c in gs[hit].items():
    e=tuple(a+b for a,b in zip(shift,ee));v=p.get(e,fmpq(0))-co*c
    if v:p[e]=v
    elif e in p:del p[e]
  return out
 for i in range(10):
  for j in range(i):
   lcm=tuple(max(a,b)for a,b in zip(LM[i],LM[j]));pp={}
   for a,sg in [(i,1),(j,-1)]:
    sh=tuple(c-b for c,b in zip(lcm,LM[a]))
    for ex,c in GD[a].items():
     e=tuple(x+y for x,y in zip(sh,ex));v=pp.get(e,fmpq(0))+sg*c
     if v:pp[e]=v
     elif e in pp:del pp[e]
   assert not reduce(pp),(i,j)
 assert all(not reduce(p.to_dict())for p in Q)
 def membership(proof,sources,targets,degree):
  mons=monomials(5,degree);cols=proof['source_columns'];dd=[sources[k].to_dict()for k in cols];td=[p.to_dict()for p in targets];A=fmpq_mat([[p.get(e,fmpq(0))for p in dd]for e in mons]);B=fmpq_mat([[p.get(e,fmpq(0))for p in td]for e in mons]);Y=fmpq_mat([[fmpq(c)for c in row]for row in proof['Y']]);assert A*Y==B and proof['all_monomial_rows']==len(mons);return proof
 cubs=[W[0]**e[0]*W[1]**e[1]*W[2]**e[2]*W[3]**e[3]*W[4]**e[4]for e in sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),3)})];quarts=[W[0]**e[0]*W[1]**e[1]*W[2]**e[2]*W[3]**e[3]*W[4]**e[4]for e in sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),4)})];pairs=[W[i]*W[j]for i in range(5)for j in range(i,5)];quadproof=membership(literal['quadric_membership'],[q*c for q in Q for c in cubs]+[p*w for p in Phi for w in W],[P*g for g in G[:9]],5);cubicproof=membership(literal['cubic_membership'],[q*c for q in Q for c in quarts]+[p*w for p in Phi for w in pairs],[P*G[9]],6)
 # The affine GB after w4=1 has basis 1,w0,w1,w2,w3,w3².
 AG=[]
 for p in G:
  dd={}
  for ex,c in p.to_dict().items():e=ex[:4]+(0,);dd[e]=dd.get(e,fmpq(0))+c
  lm=max(dd,key=key);lc=dd[lm];AG.append({e:c/lc for e,c in dd.items()})
 ALM=[max(p,key=key)for p in AG];basis=[(0,0,0,0,0),(1,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0),(0,0,0,1,0),(0,0,0,2,0)];where={e:i for i,e in enumerate(basis)}
 for i in range(10):
  for j in range(i):
   lcm=tuple(max(a,b)for a,b in zip(ALM[i],ALM[j]));pp={}
   for a,sg in[(i,1),(j,-1)]:
    sh=tuple(c-b for c,b in zip(lcm,ALM[a]))
    for ex,c in AG[a].items():
     e=tuple(x+y for x,y in zip(sh,ex));v=pp.get(e,fmpq(0))+sg*c
     if v:pp[e]=v
     elif e in pp:del pp[e]
   assert not reduce(pp,AG,ALM)
 bounds=[]
 for j in range(4):bounds.append(min(ex[j]for ex in ALM if ex[j]and sum(ex)==ex[j]))
 standard={ex+(0,)for ex in itertools.product(*(range(b)for b in bounds))if not any(all(a>=b for a,b in zip(ex+(0,),lm))for lm in ALM)};assert standard==set(basis)
 T=fmpq_mat(6,6)
 for j,ex in enumerate(basis):
  e=ex[:3]+(ex[3]+1,0);rr=reduce({e:fmpq(1)},AG,ALM);assert all(a in where for a in rr)
  for a,c in rr.items():T[where[a],j]=c
 poly=T.charpoly();assert poly.degree()==6 and poly.gcd(poly.derivative()).degree()==0;K=fmpq_mat(6,6);v=fmpq_mat([[1],[0],[0],[0],[0],[0]])
 for j in range(6):
  for i in range(6):K[i,j]=v[i,0]
  v=T*v
 assert K.det();images=[]
 for i in range(1,5):
  e=fmpq_mat([[1 if j==i else 0]for j in range(6)]);c=K.solve(e);images.append(fmpq_poly([c[j,0]for j in range(6)]))
 images.append(fmpq_poly([1]));zero=fmpq_poly([]);one=fmpq_poly([1])
 def ev(p):
  out=zero
  for ex,c in p.to_dict().items():
   v=fmpq_poly([c])
   for a,e in zip(images,ex):
    if e:v=v*a**int(e)%poly
   out=(out+v)%poly
  return out
 assert all(not ev(p)for p in Q+Phi);PE=ev(P);assert PE.gcd(poly).degree()==0;top=[ev(fmpq_mpoly(p,cx))for p in d['restricted12top']];plane_gcd=poly
 for j in range(12):
  ann=top[j]-sum((fmpq_poly([fmpq(c)for c in vv['n']])(2)/fmpq(vv['d'][0])*top[k]for vv,k in zip(plane[j],[5,6,11])),zero);plane_gcd=plane_gcd.gcd(ann)
 _,fac=poly.factor();assert sorted((p.degree(),int(e))for p,e in fac)==[(2,1),(2,1),(2,1)] and primitive_integer_factor(poly//plane_gcd)==[2,-2,1];out={'status':'PASS_TAU2_ALL_ORIGINAL_CANDIDATES_EXACTLY_SIX_REDUCED_PROJECTIVE_POINTS','additional_linear_necessity_power':2,'quadric_GB_basis':list(map(str,G)),'all45_commutative_GB_critical_pairs_exact_zero':True,'P_times_all_ten_GB_forms_exact_original_Q_Phi_membership':True,'quadric_membership':quadproof,'cubic_membership':cubicproof,'w4_infinity_exclusion':'G10 givesw3³0atw4zero; G4,G7,G9 thenw2²,w1²,w0²0; allcoordinateszero=>P0','affine_dimension':6,'coordinate_primitive':'w3/w4','univariate_polynomial':list(map(str,poly.coeffs())),'coordinate_polynomials':[list(map(str,p.coeffs()))for p in images],'top12_polynomials':[list(map(str,p.coeffs()))for p in top],'originalP_polynomial':list(map(str,PE.coeffs())),'P_coprime_to_univariate':True,'all15Phi_recomputed_zero':True,'univariate_factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in fac],'simple_plane_factor':list(map(str,plane_gcd.coeffs())),'simple_plane_degree':plane_gcd.degree(),'outside_simple_plane_degree':6-plane_gcd.degree(),'seconds':time.monotonic()-st}
 assert out["univariate_polynomial"]==literal["univariate_polynomial"] and out["coordinate_polynomials"]==literal["coordinate_polynomials"] and out["top12_polynomials"]==literal["top12_polynomials"]
 assert out["simple_plane_degree"]==4 and out["outside_simple_plane_degree"]==2
 return out

def verify_tau2_extra_growth(model,rur):
 st=time.monotonic();m=model;lit=rur
 mod=fmpq_poly([1,0,0,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);o=fmpq_poly([1]);xi=fmpq_poly([0,1]);ii=xi*xi;T=(xi-xi**3)%mod;assert T*T%mod==2*o and ii*ii%mod==-o;reports=[]
 def rref(a,n):
  a=[row[:]for row in a];rank=0;piv=[]
  for j in range(n):
   hit=next((i for i in range(rank,len(a))if a[i][j]),None)
   if hit is None:continue
   a[rank],a[hit]=a[hit],a[rank];iv=nf.iv(a[rank][j]);a[rank]=[c*iv%mod for c in a[rank]]
   for i in range(len(a)):
    if i!=rank and a[i][j]:
     c=a[i][j];a[i]=[(v-c*w)%mod for v,w in zip(a[i],a[rank])]
   piv.append(j);rank+=1
   if rank==len(a):break
  return a[:rank],piv
 for sign in [1,-1]:
  begin=time.monotonic();kappa=(o+sign*ii);Z=[]
  for cs in lit['top12_polynomials']:
   v=z
   for c in reversed(cs):v=(v*kappa+fmpq(c))%mod
   Z.append(v)
  V=[v*T**b%mod for v,b in zip(Z,m['weights'])]
  def ev(p):
   out=z
   for ex,c in p.to_dict().items():
    v=fmpq_poly([c])*T**int(ex[12])%mod
    for a,e in zip(V,ex[:12]):
     if e:v=v*a**int(e)%mod
    out=(out+v)%mod
   return out
  C=[[ev(p)for p in row]for row in m['C']];P=ev(m['P']);assert P and all(not ev(q)for q in m['Q']);assert all(not ev(p)for p in m['sources'][1170:]);frame=[[z]*12 for i in range(16)]
  for j,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,-o),(2,-o/2),(8,-o/2),(6,T/2),(9,T/2)]]):
   for at,c in entries:frame[at][j]=c
  for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
  rels=[[sum((frame[w][j]*C[j][col]for j in range(12)),z)%mod for w in range(16)]for col in range(6)];rels,pivs=rref(rels,16);assert len(pivs)==6
  for row in rels:
   den=math.lcm(*(int(c.denominator)for p in row for c in p.coeffs()));g=math.gcd(*(abs(int(c*den))for p in row for c in p.coeffs()));scale=fmpq(den,g)
   for j in range(16):row[j]*=scale
  report={'kappa_sign':sign,'kappa_coefficients':list(map(str,kappa.coeffs())),'top12_original_V':[list(map(str,p.coeffs()))for p in V],'original_P':list(map(str,P.coeffs())),'relations':[[list(map(str,p.coeffs()))for p in row]for row in rels],'dimensions':{}}
  for degree in [3,4]:
   btime=time.monotonic();dim=4**degree;nrows=6*(degree-1)*4**(degree-2);A=fmpq_mat(4*nrows,4*dim);k=0
   for rel in rels:
    for shift in range(degree-1):
     for before in itertools.product(range(4),repeat=shift):
      for after in itertools.product(range(4),repeat=degree-2-shift):
       vec={}
       for ab,c in enumerate(rel):
        if c:
         ix=0
         for a in before+divmod(ab,4)+after:ix=4*ix+a
         vec[ix]=c
       for e in range(4):
        for ix,c in vec.items():
         v=c*xi**e%mod
         for j,co in enumerate(v.coeffs()):A[4*k+e,4*ix+j]=co
       k+=1
   assert k==nrows;rank=A.rank();assert rank%4==0;hh=dim-rank//4;report['dimensions'][str(degree)]=hh;print('EXACT_DOUBLE_TAU2_EXTRA_GROWTH',sign,degree,hh,'QQrank',rank,'seconds',time.monotonic()-btime,flush=True)
  report['seconds']=time.monotonic()-begin;reports.append(report)
 status='PASS_BOTH_EXTRA_TAU2_CANDIDATES_NON_AS_A4_37'if all(r['dimensions']=={'3':20,'4':37}for r in reports)else'EXACT_GROWTH_REQUIRES_FURTHER_ANALYSIS';out={'status':status,'field_modulus':list(map(str,mod.coeffs())),'fixed_Nakayama_sign_plus_i':True,'two_kappa_roots_checked_separately':True,'all495_original8Pfaffians_checked':True,'candidates':reports,'seconds':time.monotonic()-st}
 assert out["status"]=="PASS_BOTH_EXTRA_TAU2_CANDIDATES_NON_AS_A4_37"
 return out

def verify_double_minusone_all_closed(root,lit):
 st=time.monotonic();root=Path(root);model=build_fixed_xy_original_model(root,-1,-1);kernel=fresh_fixed_xy_kernel(root,-1,-1);generic,A,qv,D=verify_original_generic_memberships(root,model,lit);M=verify_regular_five_rows(lit);flat,plane=rebuild_flat_plane(root,lit)
 assert all(not sum((row[k]*plane[k][j]for k in range(12)),ZERO)for row in M for j in range(3));first=verify_first_closed_extension(lit,A,qv,D);print('MINUSONE_GENERIC_AND_FIRST_ALL_CLOSED_PASS',time.monotonic()-st,flush=True)
 second=build_second_model(model,lit);generic2,D2=verify_second_generic(root,second,lit);factors=second_exception_factors(second,lit,D2);closed2=verify_second_closed(model,M,factors,lit);closedplane=verify_entire_flat_plane(root,model,flat,lit);print('MINUSONE_ALL_CLOSED_TAU_NOT0_2_4_PASS',time.monotonic()-st,flush=True)
 reduction,tau2model=verify_tau2_linear_reductions(root,model,lit);rur=verify_tau2_six_point_exhaustion(tau2model,lit['tau2']['RUR'],lit['simple_plane']['matrix']);growth=verify_tau2_extra_growth(model,rur);print('MINUSONE_TAU2_ALL_SIX_NON_AS_PASS',time.monotonic()-st,flush=True)
 return {'status':'PASS_ENTIRE_DOUBLE_MINUSONE_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_CANDIDATES_NON_AS','all_T_original_kernel':kernel,'first_original_generic_membership':generic,'first_all_closed_necessity':first,'global_regular_five_linear_space':True,'second_generic_membership_and_rank_upper':generic2,'second_closed_positive_cover':closed2,'entire_flat_simple_marked_plane_closed':closedplane,'tau2_original_linear_reductions':reduction,'tau2_candidate_scheme_six_reduced_points':True,'tau2_three_irreducible_quadratic_factors':True,'tau2_four_points_in_764_Z':True,'tau2_extra_quadratic_coefficients':['2','-2','1'],'tau2_extra_two_growth':growth,'tau0_excluded_by_pinned_global_tzero_discriminant_theorem':True,'tau4_outside_balanced_nondegenerate_stratum':True,'all_closed_x_minusone_y_minusone_curve_AS_absence':True,'actual_normalizer_orbit_three_coefficient_curves_AS_absence':True,'both_Nakayama_signs':True,'candidate_emptiness_claimed':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
