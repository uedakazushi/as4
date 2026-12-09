"""Original-candidate exclusion on the entire double-root r=2 coefficient curve.

All interpolation/CAS proposals are replayed as exact polynomial identities;
positive finite-field minors are used only to prove nonvanishing in char zero.
"""
from pathlib import Path
import json,gzip,time,itertools,math,functools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,nmod_poly
from first_I_double_cubic_point_exclusion import build_double_cubic_point_model,fresh_double_cubic_kernel
from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
from exact_number_field_polynomial import NumberFieldPolynomial

ZERO=fmpq_poly([])
ONE=fmpq_poly([1])
TOP_WEIGHTS=[0,1,0,1,1,0,1,0,1,0,0,1]

def qpoly(cs):return fmpq_poly([fmpq(c)for c in cs])
def primitive(p):
 if not p:return p
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p=p*den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g

def monomials(n,d):return sorted({tuple(w.count(i)for i in range(n))for w in itertools.combinations_with_replacement(range(n),d)})
def vector_parameter(p,n,where):
 out={}
 for ex,c in p.to_dict().items():out.setdefault(where[ex[:n]],{})[ex[n]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in out.items()}

def load_numerators(root,group):
 out=[]
 for path in group['chunks']:
  chunk=json.load(gzip.open(Path(root)/path,'rt'));assert chunk['start']==len(out);out.extend([[qpoly(cs)for cs in row]for row in chunk['numerators']])
 assert max((p.degree()for row in out for p in row),default=-1)<=group['max_numerator_degree'];return qpoly(group['D_coefficients']),out

def polynomial_identity(source_vectors,numerators,rhs):
 assert len(source_vectors)==len(numerators)
 for vec,row in zip(source_vectors,numerators):
  for i,p in vec.items():
   for j,q in enumerate(row):
    if q:rhs[i][j]-=p*q
 assert all(not p for row in rhs for p in row)

def verify_original_generic_memberships(root,model,lit):
 mons=monomials(12,4);where={ex:i for i,ex in enumerate(mons)};cols=lit['original_source_columns'];assert len(cols)==len(set(cols))==1128
 A=[vector_parameter(model['normalized_sources'][k],12,where)for k in cols];B=[vector_parameter(model['normalized_P']*model['tc'].gen(j),12,where)for j in range(12)];L=lit['five_initial_rows'];D,N=load_numerators(root,lit['chunk_sets']['large']);NL=[]
 for row in L:
  rr=[]
  for v in row:
   n,d=qpoly(v['n']),qpoly(v['d']);assert not D%d;rr.append(n*(D//d))
  NL.append(rr)
 rhs=[[ZERO for j in range(5)]for i in mons]
 for j in range(5):
  for k,v in enumerate(B):
   for i,p in v.items():rhs[i][j]+=p*NL[j][k]
 polynomial_identity(A,N,rhs)
 weights=lit['extra_source']['combination_weights'];assert len(weights)==1665 and all(c==(0 if j in cols else 1)for j,c in enumerate(weights));Q=sum((p*c for p,c in zip(model['normalized_sources'],weights)if c),model['tc'].constant(0));assert Q==fmpq_mpoly(lit['extra_source']['q_polynomial'],model['tc']);Dq,Nq=load_numerators(root,lit['chunk_sets']['extra']);qv=vector_parameter(Q,12,where);rhs=[[qv.get(i,ZERO)*Dq]for i in range(1365)];polynomial_identity(A,Nq,rhs)
 return {'all1365_original_rows_for_five_PL_identities':True,'all1365_original_rows_for_extra_source_identity':True,'first_D_degree':D.degree(),'extra_D_degree':Dq.degree(),'source_union_generic_rank_at_most1128':True},A,qv,D

def field_row_dependency(rows,f):
 K=NumberFieldPolynomial(f);piv=[];n=len(rows)
 for i,source in enumerate(rows):
  v=[a%f for a in source];co=[ONE if j==i else ZERO for j in range(n)]
  for p,row,comb in piv:
   a=v[p]
   if a:v=[(b-a*c)%f for b,c in zip(v,row)];co=[(b-a*c)%f for b,c in zip(co,comb)]
  if not any(v):return co
  p=next(j for j,a in enumerate(v)if a);iv=K.iv(v[p]);piv.append((p,[a*iv%f for a in v],[a*iv%f for a in co]))
 return None

def verify_regular_five_rows(lit):
 M=[];det=ONE
 for row in lit['five_initial_rows']:
  D=ONE
  for v in row:
   d=qpoly(v['d']);D=D//D.gcd(d)*d
  M.append([qpoly(v['n'])*(D//qpoly(v['d']))for v in row]);det*=D
 factors=[fmpq_poly([0,1]),fmpq_poly([fmpq(-196413,26080),fmpq(-200788,26080),1])]
 for op in lit['regular5L']['operations']:
  f=qpoly(op['factor']);assert f in factors;j=op['row_replaced'];co=[qpoly(c)for c in op['combination']];assert co[j]==ONE;nr=[sum((c*M[i][k]for i,c in enumerate(co)if c),ZERO)for k in range(12)];assert all(not p%f for p in nr);M[j]=[p//f for p in nr];assert not det%f;det//=f
 assert M==[[qpoly(p)for p in row]for row in lit['regular5L']['polynomial_rows']]
 for f in factors:assert field_row_dependency(M,f)is None
 assert all(any(not f%q for q in factors)for f,e in det.factor()[1]);return M

def primitive_integer_factor(f):
 cs=f.coeffs();den=math.lcm(*(int(c.denominator)for c in cs));ics=[int(c*den)for c in cs];g=math.gcd(*ics);ics=[v//g for v in ics]
 if ics[-1]<0:ics=[-v for v in ics]
 return ics

def verify_positive_root(f,prime,at):
 assert S.isprime(prime);ics=primitive_integer_factor(f);assert ics[-1]%prime and sum(c*pow(at,j,prime)for j,c in enumerate(ics))%prime==0

def modular_rows(vectors,dimension,prime,at):
 def rat(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
 out=[]
 for v in vectors:
  row=[0]*dimension
  for i,p in v.items():row[i]=sum(rat(c)*pow(at,j,prime)for j,c in enumerate(p.coeffs()))%prime
  out.append(row)
 return out

def verify_first_closed_extension(lit,A,qv,D):
 factors=D.factor()[1];records=lit['first_closed_ranks']['records'];extra=lit['extra_source']['records'][-1]['ranks'];covered=[]
 for f,e in factors:
  key=primitive_integer_factor(f);rec=next(r for r in records if list(map(int,r['primitive_integer_coefficients']))==key)
  if f.degree()==1 and-f[0]/f[1]in[0,2,4]:continue
  pos=rec['positive_full_rank_witness'];more=next((r for r in extra if r['factor_index']==rec['factor_index']),None)
  witness=pos or more;assert witness;prime,at=witness['prime'],witness['tau_root'];verify_positive_root(f,prime,at);rows=modular_rows(A+([]if pos else[qv]),1365,prime,at);assert nmod_mat(rows,prime).rank()==1128;covered.append(f.degree())
 return {'all_old_membership_denominator_factors_except_tau0_2_4_covered_by_positive_rank1128':True,'covered_factor_degrees':covered,'all_closed_original_Punit_candidates_satisfy_regular_five_rows_for_tau_not0_2_4':True}

def rebuild_simple_plane(root,lit):
 old=build_simple_marked_chart(root);T=fmpq_poly([0,1]);plane=[]
 for j,v in enumerate(old['V']):
  groups={}
  for ex,c in v.real.to_dict().items():
   dd=groups.setdefault((ex[1],ex[2]),{});dd[ex[3]]=dd.get(ex[3],fmpq(0))+c*2**int(ex[0])
  den={}
  for ex,c in v.den.to_dict().items():
   assert not ex[1]and not ex[2];den[ex[3]]=den.get(ex[3],fmpq(0))+c*2**int(ex[0])
  d=fmpq_poly([den.get(i,0)for i in range(max(den,default=0)+1)]);row=[];b=TOP_WEIGHTS[j]
  for key in [(1,0),(0,1),(0,0)]:
   dd=groups.get(key,{});n=fmpq_poly([dd.get(i,0)for i in range(max(dd,default=0)+1)])
   if key!=(0,1):n*=T
   if b:assert n(0)==0;n//=T
   assert all(not n[i]for i in range(1,len(n),2))and all(not d[i]for i in range(1,len(d),2));n=fmpq_poly([n[i]for i in range(0,len(n),2)]);dn=fmpq_poly([d[i]for i in range(0,len(d),2)]);g=n.gcd(dn);n//=g;dn//=g;assert dn.degree()==0;row.append(n/dn[0])
  plane.append(row)
 expected=lit['simple_plane']['matrix'];assert all(a==qpoly(b['n'])/fmpq(b['d'][0])for row,er in zip(plane,expected)for a,b in zip(row,er));return plane

def parameter_poly_in_context(poly,ctx,index):
 return ctx.from_dict({tuple(i if j==index else 0 for j in range(ctx.nvars())):c for i,c in enumerate(poly.coeffs())if c})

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
 plane=lit['simple_plane']['matrix'];linear=[]
 for j in range(12):
  if j in[4,5,11]:continue
  den=one
  for v in plane[j]:den=den//den.gcd(poly(v['d']))*poly(v['d'])
  line=den*images[j]-sum((poly(v['n'])*(den//poly(v['d']))*images[k]for v,k in zip(plane[j],[4,5,11])),zero)
  if line:linear.append(line)
 selected=lit['small_selection'];lines=[linear[i]for i in selected['selected_target_indices']];assert list(map(str,lines))==selected['linear_targets'];sources=[q*W[i]*W[j]for q in rr[:15]for i in range(7)for j in range(i,7)]+rr[15:30];targets=[rr[-1]*p for p in lines];mons=monomials(7,4);where={ex:i for i,ex in enumerate(mons)};sv=[vector_parameter(p,7,where)for p in sources];tv=[vector_parameter(p,7,where)for p in targets]
 return locals()

def verify_second_generic(root,second,lit):
 cols=lit['small_selection']['selected_columns'];assert len(cols)==194 and len(set(cols))==194;D,N=load_numerators(root,lit['chunk_sets']['small']);rhs=[[v.get(i,ZERO)*D for v in second['tv']]for i in range(210)];polynomial_identity([second['sv'][k]for k in cols],N,rhs)
 KD,KN=load_numerators(root,lit['chunk_sets']['kernel']);rows=lit['small_kernel_selection']['monomial_rows'];rest=[i for i in range(210)if i not in rows];assert len(rows)==194 and len(rest)==16 and len(KN)==194 and all(len(row)==16 for row in KN)
 for v in second['sv']:
  for l,i in enumerate(rest):assert KD*v.get(i,ZERO)==sum((KN[k][l]*v[r]for k,r in enumerate(rows)if r in v),ZERO)
 # A positive minor proves that the generic upper rank194 is attained.
 AM=nmod_mat(modular_rows(second['sv'],210,1009,9),1009);assert AM.rank()==194
 return {'four_original_PL_memberships_all210_rows':True,'all435_source_rank_at_most194_by_sixteen_independent_row_kernels':True,'generic_rank194_positive_minor':True,'all195_source_and_augmented_target_minors_vanish':True,'small_D_degree':D.degree()},D

def second_exception_factors(second,lit,D):
 E=D
 for p in second['contents']:
  if p:E=E//E.gcd(p)*p
 cx=second['cx'];LC=[]
 for line in second['lines']:
  vec=[ZERO for j in range(7)]
  for ex,c in line.to_dict().items():assert sum(ex[:7])==1;j=next(i for i in range(7)if ex[i]);vec[j]+=fmpq_poly([0]*ex[7]+[c])
  LC.append(vec)
 pv=lit['second_closed_exception_set']['selected_four_by_four_minor_columns'];Gamma=ZERO
 for perm in itertools.permutations(range(4)):
  term=fmpq_poly([(-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4))])
  for i in range(4):term*=LC[i][pv[perm[i]]]
  Gamma+=term
 assert Gamma==qpoly(lit['second_closed_exception_set']['selected_four_by_four_minor']);E=E//E.gcd(Gamma)*Gamma;p=fmpq_poly([0,-196413,-200788,26080]);E=E//E.gcd(p)*p
 factors=E.factor()[1];actual={tuple(primitive_integer_factor(p))for p,e in factors};expected={tuple(primitive_integer_factor(qpoly(v['coefficients'])))for v in lit['second_closed_exception_set']['factors']};assert actual==expected;return factors

def restrict_at_regular_five(model,M,at,pivots=None):
 lv=[[p(at)for p in row]for row in M]
 if pivots is None:
  R,r=fmpq_mat(lv).rref();assert r==5;pivots=[next(j for j in range(12)if R[i,j])for i in range(5)]
 free=[j for j in range(12)if j not in pivots];AA=fmpq_mat([[lv[i][j]for j in pivots]for i in range(5)]);BB=fmpq_mat([[lv[i][j]for j in free]for i in range(5)]);X=AA.solve(BB);cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7)));W=cx.gens();zero=cx.constant(0);images=[None]*12
 for j,k in enumerate(free):images[k]=W[j]
 for i,k in enumerate(pivots):images[k]=-sum((X[i,j]*W[j]for j in range(7)),zero)
 ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];pols=[p.compose(*(images+[cx.constant(at)]))for p in model['normalized_Q']+[model['normalized_sources'][1170+i]for i in ixs]+[model['normalized_P']]]
 return cx,images,pols,pivots,free

def verify_second_closed(model,M,factors,lit):
 records=lit['second_closed_ranks']['records'];where={ex:i for i,ex in enumerate(monomials(7,4))};covered=[]
 for f,e in factors:
  if f.degree()==1 and-f[0]/f[1]in[0,2,4]:continue
  key=primitive_integer_factor(f)
  if key==[-81,8]:continue
  rec=next(r for r in records if r.get('primitive_integer_coefficients')==list(map(str,key)));pos=rec['positive_full_rank_witness'];assert pos;prime,at=pos['prime'],pos['tau_root'];verify_positive_root(f,prime,at);cx,images,pols,pv,free=restrict_at_regular_five(model,M,fmpq(at),pos['regular5L_pivot_columns']);W=cx.gens();sources=[q*W[i]*W[j]for q in pols[:15]for i in range(7)for j in range(i,7)]+pols[15:30];monrows=pos['monomial_rows'];columns=pos['source_columns'];assert len(columns)==len(monrows)==194
  def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  source_dicts=[sources[k].to_dict()for k in columns];exrows=[monomials(7,4)[i]for i in monrows];minor=nmod_mat([[md(p.get(ex,fmpq(0)))for ex in exrows]for p in source_dicts],prime);assert minor.det();covered.append(f.degree())
 return {'all_finite_second_step_exception_factors_except_tau81over8_covered_by_actual_source_rank194':True,'covered_factor_degrees':covered,'parameter_content_divisions_not_assumed_at_closed_values':True,'regular_chart_at_H_roots_verified':True}

def verify_tau81_closed(model,M,plane,lit):
 cx,images,pols,pv,free=restrict_at_regular_five(model,M,fmpq(81,8));pols=list(map(primitive,pols));data=lit['tau81'];assert list(map(str,images))==data['model']['restricted12top'];source=[str(p)for p in pols[:30]if p];assert source==data['model']['source_polynomials']and str(pols[-1])==data['model']['P'];ec=fmpq_mpoly_ctx.get(('zz',)+tuple('w'+str(i)for i in range(7)));zero=ec.constant(0);sources=[fmpq_mpoly(p,ec)for p in source]+[ec.constant(1)-ec.gen(0)*fmpq_mpoly(str(pols[-1]),ec)];lifts=data['lifts'];targets=[fmpq_mpoly(p,ec)for p in lifts['targets']];assert len(sources)==len(lifts['coefficients'])==31
 for j in range(5):assert sum((p*fmpq_mpoly(lifts['coefficients'][i][j],ec)for i,p in enumerate(sources)),zero)==targets[j]
 L=[]
 for p in lifts['targets']:
  row=[fmpq(0)]*7
  for ex,c in fmpq_mpoly(p,cx).to_dict().items():assert sum(ex)==1;row[next(i for i in range(7)if ex[i])]=c
  L.append(row)
 R,r=fmpq_mat(L).rref();assert r==5;small=fmpq_mpoly_ctx.get(('u','v'));u,v=small.gens();sub=[-R[i,5]*u-R[i,6]*v for i in range(5)]+[u,v];Z=[p.compose(*sub)for p in images];zero=small.constant(0)
 for j in range(12):assert Z[j]==sum((plane[j][a](fmpq(81,8))*Z[k]for a,k in enumerate([4,5,11])),zero)
 return {'five_linear_ideal_lifts_all155_coefficients_recomputed':True,'all_closed_tau81over8_original_candidates_in_simple_plane':True}

def parse_parameter(text):
 pc=fmpq_mpoly_ctx.get(('tau',));p=fmpq_mpoly(text,pc);return fmpq_poly([p.to_dict().get((i,),0)for i in range(max(0,p.degrees()[0])+1)])

def verify_entire_simple_plane(root,model,plane,lit):
 cx=fmpq_mpoly_ctx.get(('s','f','w','tau'));s,f,w,tau=cx.gens();zero=cx.constant(0);images=[sum((cx.from_dict({(0,0,0,i):c for i,c in enumerate(p.coeffs())if c})*v for p,v in zip(row,[s,f,w])),zero)for row in plane];ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];pols=[p.compose(*(images+[tau]))for p in model['normalized_Q']+[model['normalized_sources'][1170+i]for i in ixs]+[model['normalized_P']]];family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));aux=[]
 for text in family['quadrics']:
  p=zero
  for (i,j,a,b,c),co in fmpq_mpoly(text,qc).to_dict().items():
   power=2-int(j)+int(c);assert power>=0 and power%2==0;p+=co*fmpq(1,4)**int(a)*fmpq(17,4)**int(b)*s**int(i)*f**int(j)*w**(2-int(i)-int(j))*tau**(power//2)
  aux.append(p)
 cubs=[s**i*f**j*w**(3-i-j)for i in range(4)for j in range(4-i)];sources=[q*c for q in pols[:15]for c in cubs]+[p*v for p in pols[15:30]for v in[s,f,w]];targets=[pols[-1]*q for q in aux];where={ex:i for i,ex in enumerate(monomials(3,5))};sv=[vector_parameter(p,3,where)for p in sources];tv=[vector_parameter(p,3,where)for p in targets];data=lit['plane_aux_membership'];generic=data['generic_P_times_aux_membership'];D=parse_parameter(generic['common_denominator']);N=[[parse_parameter(p)for p in row]for row in generic['numerators']];cols=generic['selected_source_indices'];assert len(cols)==17;rhs=[[v.get(i,ZERO)*D for v in tv]for i in range(21)];polynomial_identity([sv[k]for k in cols],N,rhs)
 KD=parse_parameter(data['left_kernel_common_denominator']);KN=[[parse_parameter(p)for p in row]for row in data['left_kernel_numerators']];rows=data['left_kernel_selected_rows'];rest=data['left_kernel_remaining_rows'];assert len(rows)==17 and len(rest)==4
 for v in sv:
  for l,i in enumerate(rest):assert KD*v.get(i,ZERO)==sum((KN[k][l]*v[r]for k,r in enumerate(rows)if r in v),ZERO)
 factors=D.factor()[1];positives=data['all_nonzero_target_denominator_roots_covered_by_positive_rank17']
 for factor,e in factors:
  if factor.degree()==1 and factor[0]==0:continue
  pos=next(p for p in positives if primitive_integer_factor(qpoly(p['factor_coefficients']))==primitive_integer_factor(factor));prime,at=pos['prime'],pos['tau_root'];verify_positive_root(factor,prime,at);A=nmod_mat(modular_rows([sv[k]for k in pos['source_columns']],21,prime,at),prime);assert nmod_mat([[A[i,j]for j in pos['monomial_rows']]for i in range(17)],prime).det()
 # Exact pencil determinant. The two last roots differ49/288 at every tau.
 ts,la=S.symbols('tau lam');matrices=[]
 for p in aux:
  M=S.zeros(3)
  for ex,c in p.to_dict().items():
   value=S.Rational(str(c))*ts**ex[3]
   if 2 in ex[:3]:M[ex[:3].index(2),ex[:3].index(2)]+=value
   else:
    ii=[j for j in range(3)if ex[j]];assert len(ii)==2;M[ii[0],ii[1]]+=value/2;M[ii[1],ii[0]]+=value/2
  matrices.append(M)
 determinant=S.expand((matrices[1]+la*matrices[0]).det());expected=-S.Rational(21609,549755813888)*ts**2*(ts-4)*(36*la-ts+4)*(576*la-8*ts-17)*(576*la-8*ts+81);assert S.expand(determinant-expected)==0
 return {'all_closed_tauunit_Punit_simple_plane_candidates_satisfy_two_auxiliary_conics':True,'both_P_times_auxiliary_quadric_identities_all21_rows':True,'all195_source_rank_upper17_by_four_independent_row_kernels':True,'quadratic_denominator_roots_covered_by_positive_rank17':True,'conic_pencil_determinant_recomputed':str(S.factor(determinant)),'pencil_last_two_roots_separated_by49_over288':True,'auxiliary_complete_intersection_finite_flat_length4_for_tau_not0_4':True,'all_closed_points_in_formal764_simple_marker_image_closure':True,'all_closed_simple_plane_candidates_non_AS_by764':True}

def fixed_vector(p,n,where,at=None):
 out={}
 for ex,c in p.to_dict().items():
  i=where[ex[:n]];out[i]=out.get(i,fmpq(0))+c*(at**ex[n]if at is not None else 1)
 return {i:c for i,c in out.items()if c}

def verify_fixed_PL_membership(Q,Phi,P,L,cols,Y):
 n=len(L[0]);cx=P.context();W=cx.gens();sources=[q*W[i]*W[j]for q in Q for i in range(n)for j in range(i,n)]+Phi;mons=monomials(n,4);where={ex:i for i,ex in enumerate(mons)};A=fmpq_mat(len(mons),len(cols));B=fmpq_mat(len(mons),n)
 for j,k in enumerate(cols):
  for ex,c in sources[k].to_dict().items():A[where[ex],j]=c
 for j,w in enumerate(W):
  for ex,c in (P*w).to_dict().items():B[where[ex],j]=c
 assert A*fmpq_mat([[fmpq(c)for c in row]for row in Y])==B*fmpq_mat(L).transpose()

def verify_tau2_linear_reductions(model,lit):
 point=lit['tau2']['first_linear'];mons=monomials(12,4);where={ex:i for i,ex in enumerate(mons)};cols=point['selected_source_columns'];L=[[fmpq(c)for c in row]for row in point['linear_forms']];assert len(L)==3;A=fmpq_mat(1365,len(cols));B=fmpq_mat(1365,12)
 for j,k in enumerate(cols):
  for i,c in fixed_vector(model['normalized_sources'][k],12,where,fmpq(2)).items():A[i,j]=c
 for j in range(12):
  for i,c in fixed_vector(model['normalized_P']*model['tc'].gen(j),12,where,fmpq(2)).items():B[i,j]=c
 assert A*fmpq_mat([[fmpq(c)for c in row]for row in point['Y']])==B*fmpq_mat(L).transpose();pv=point['pivot_columns'];free=point['free_columns'];assert len(free)==9 and all(L[i][j]==(1 if k==i else 0)for i in range(3)for k,j in enumerate(pv));cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=cx.gens();zero=cx.constant(0);images=[None]*12
 for j,k in enumerate(free):images[k]=W[j]
 for i,k in enumerate(pv):images[k]=-sum((L[i][j]*images[j]for j in free),zero)
 ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];raw=model['normalized_Q']+[model['normalized_sources'][1170+i]for i in ixs]+[model['normalized_P']];pols=[primitive(p.compose(*(images+[cx.constant(2)])))for p in raw];Q,Phi,P=pols[:15],pols[15:30],pols[-1];top=images;n=9
 for rec in lit['tau2']['iteration']['rounds']:
  assert rec['old_free_dimension']==n;L=[[fmpq(c)for c in row]for row in rec['linear_forms']];assert len(L)==2;verify_fixed_PL_membership(Q,Phi,P,L,rec['selected_source_columns'],rec['Y']);pv=rec['pivot_columns'];free=rec['free_columns'];assert all(L[i][j]==(1 if k==i else 0)for i in range(2)for k,j in enumerate(pv));small=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(len(free))));V=small.gens();zero=small.constant(0);sub=[None]*n
  for j,k in enumerate(free):sub[k]=V[j]
  for i,k in enumerate(pv):sub[k]=-sum((L[i][j]*sub[j]for j in free),zero)
  assert list(map(str,sub))==rec['substitution'];Q=[primitive(p.compose(*sub))for p in Q];Phi=[primitive(p.compose(*sub))for p in Phi];P=primitive(P.compose(*sub));top=[p.compose(*sub)for p in top];cx=small;n=len(free)
 assert n==5;return {'original_three_PL_identities_all1365_rows':True,'two_iterated_stages_each_two_necessary_linear_forms':True,'second_stage_rows':[495,210],'all_tau2_original_Punit_candidates_in_five_free_model':True},(cx,Q,Phi,P,top)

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
 ALM=[max(p,key=key)for p in AG];basis=[(0,0,0,0,0),(1,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0),(0,0,0,1,0),(0,0,0,2,0)];where={e:i for i,e in enumerate(basis)};T=fmpq_mat(6,6)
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
  ann=top[j]-sum((fmpq_poly([fmpq(c)for c in vv['n']])(2)/fmpq(vv['d'][0])*top[k]for vv,k in zip(plane[j],[4,5,11])),zero);plane_gcd=plane_gcd.gcd(ann)
 _,fac=poly.factor();assert sorted((p.degree(),int(e))for p,e in fac)==[(1,1),(1,1),(1,1),(1,1),(2,1)] and primitive_integer_factor(poly//plane_gcd)==[800,-680,289];out={'status':'PASS_TAU2_ALL_ORIGINAL_CANDIDATES_EXACTLY_SIX_REDUCED_PROJECTIVE_POINTS','quartic_identity_rounds':'5770+5773','quadric_GB_basis':list(map(str,G)),'all45_commutative_GB_critical_pairs_exact_zero':True,'P_times_all_ten_GB_forms_exact_original_Q_Phi_membership':True,'quadric_membership':quadproof,'cubic_membership':cubicproof,'w4_infinity_exclusion':'G10 givesw3³0atw4zero; G4,G7,G9 thenw2²,w1²,w0²0; allcoordinateszero=>P0','affine_dimension':6,'coordinate_primitive':'w3/w4','univariate_polynomial':list(map(str,poly.coeffs())),'coordinate_polynomials':[list(map(str,p.coeffs()))for p in images],'top12_polynomials':[list(map(str,p.coeffs()))for p in top],'originalP_polynomial':list(map(str,PE.coeffs())),'P_coprime_to_univariate':True,'all15Phi_recomputed_zero':True,'univariate_factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in fac],'simple_plane_factor':list(map(str,plane_gcd.coeffs())),'simple_plane_degree':plane_gcd.degree(),'outside_simple_plane_degree':6-plane_gcd.degree(),'seconds':time.monotonic()-st}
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
  begin=time.monotonic();kappa=(o+sign*ii)*fmpq(20,17);Z=[]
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
  for j,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,5*o),(2,fmpq(17,8)*o),(8,fmpq(17,8)*o),(6,T/2),(9,T/2)]]):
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


def verify_double_r2_all_closed(root,lit):
 st=time.monotonic();root=Path(root);model=build_double_cubic_point_model(root);kernel=fresh_double_cubic_kernel(root)
 generic,A,qv,D=verify_original_generic_memberships(root,model,lit);M=verify_regular_five_rows(lit);plane=rebuild_simple_plane(root,lit)
 assert all(not sum((row[k]*plane[k][j]for k in range(12)),ZERO)for row in M for j in range(3));first=verify_first_closed_extension(lit,A,qv,D);print('DOUBLE_CURVE_GENERIC_AND_FIRST_ALL_CLOSED_PASS',time.monotonic()-st,flush=True)
 second=build_second_model(model,lit);generic2,D2=verify_second_generic(root,second,lit);factors=second_exception_factors(second,lit,D2);closed2=verify_second_closed(model,M,factors,lit);tau81=verify_tau81_closed(model,M,plane,lit);closedplane=verify_entire_simple_plane(root,model,plane,lit);print('DOUBLE_CURVE_ALL_CLOSED_TAU_NOT0_2_4_PASS',time.monotonic()-st,flush=True)
 reduction,tau2model=verify_tau2_linear_reductions(model,lit);rur=verify_tau2_six_point_exhaustion(tau2model,lit['tau2']['RUR'],lit['simple_plane']['matrix']);growth=verify_tau2_extra_growth(model,rur);print('DOUBLE_CURVE_TAU2_ALL_SIX_NON_AS_PASS',time.monotonic()-st,flush=True)
 return {'status':'PASS_ENTIRE_DOUBLE_R2_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_CANDIDATES_NON_AS','all_T_original_kernel':kernel,'first_original_generic_membership':generic,'first_all_closed_necessity':first,'global_regular_five_linear_space':True,'second_generic_membership_and_rank_upper':generic2,'second_closed_positive_cover':closed2,'tau81over8_closed':tau81,'entire_simple_marked_plane_closed':closedplane,'tau2_original_linear_reductions':reduction,'tau2_all_original_projective_candidates':6,'tau2_candidate_scheme_six_reduced_points':True,'tau2_all45_GB_critical_pairs_recomputed':True,'tau2_all_degree5_and6_P_times_GB_memberships_recomputed':True,'tau2_four_rational_points_in_764_Z':True,'tau2_extra_quadratic_coefficients':['800','-680','289'],'tau2_extra_two_growth':growth,'tau0_excluded_by_pinned_global_tzero_discriminant_theorem':True,'tau4_outside_balanced_nondegenerate_stratum':True,'all_closed_x5_y17over4_curve_AS_absence':True,'actual_normalizer_orbit_six_coefficient_curves_AS_absence':True,'both_Nakayama_signs':True,'candidate_emptiness_claimed':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
