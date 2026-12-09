"""Refined all-closed triple-cubic curve exclusion, with exact source identities."""
from pathlib import Path
import json,time,itertools,functools,math,gzip
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model

def verify_refined_linear_identities(model,literal):
 st=time.monotonic();normalized_sources,pp,tc=[model[n]for n in ['normalized_sources','normalized_P','tc']];D=fmpq_poly([fmpq(c)for c in literal['D_coefficients']]);assert D.degree()==literal['expected_D_degree'];cols=literal['selected_source_columns'];assert len(cols)==len(set(cols))==1122 and all(0<=j<1665 for j in cols);nums=[[fmpq_poly([fmpq(c)for c in cs])for cs in row]for row in literal['numerators']];assert len(nums)==1122 and all(len(row)==6 for row in nums);assert max(p.degree()for row in nums for p in row)==literal['expected_max_numerator_degree']
 NL=[];piv=literal.get('pivot_columns',list(range(6)))
 for i,row in enumerate(literal['linear_forms']):
  assert len(row)==12;out=[]
  for j,v in enumerate(row):
   n=fmpq_poly([fmpq(c)for c in v['n']]);d=fmpq_poly([fmpq(c)for c in v['d']]);q,r=divmod(D,d);assert not r
   if j in piv:assert n==d*int(i==piv.index(j))
   out.append(q*n)
  NL.append(out)
 assert len(NL)==6
 mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;where={ex:i for i,ex in enumerate(mons)};R=[[fmpq_poly([])for j in range(6)]for i in range(1365)]
 def vec(q):
  out={}
  for ex,c in q.to_dict().items():out.setdefault(where[ex[:12]],{})[int(ex[12])]=c
  return {i:fmpq_poly([c.get(k,0)for k in range(max(c)+1)])for i,c in out.items()}
 for j,k in enumerate(cols):
  for i,co in vec(normalized_sources[k]).items():
   for a in range(6):R[i][a]+=co*nums[j][a]
 for k in range(12):
  for i,co in vec(pp*tc.gen(k)).items():
   for a in range(6):R[i][a]-=co*NL[a][k]
 assert all(not p for row in R for p in row)
 return D,{'all1365_polynomial_rows_times_six_targets_zero':True,'selected_original_columns':1122,'D_degree':D.degree(),'max_numerator_degree':literal['expected_max_numerator_degree'],'seconds':time.monotonic()-st}

def verify_refined_cubic_identity(model,literal):
 tauvar=S.Symbol('tau');F=GaussianMultivariateFunctionField(tauvar);fc=F.context;fz,fo=F.zero,F.one
 def pol(cs):return fc.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)if fmpq(c)})
 def func(c):return GaussianMultivariateFraction(F,pol(c['n']),fc.constant(0),pol(c['d']),True)
 L=[[func(c)for c in row]for row in literal['linear_forms']];zero=(0,)*6;Z=[{tuple(int(i==j)for i in range(6)):fo}for j in range(6)];piv=literal.get('pivot_columns',list(range(6)));free=[j for j in range(12)if j not in piv];linear=[({tuple(int(k==j)for k in range(6)):-L[piv.index(i)][free[j]]for j in range(6)if L[piv.index(i)][free[j]]}if i in piv else Z[free.index(i)])for i in range(12)];cache={}
 def add(out,term):
  for ex,c in term.items():
   v=out.get(ex,fz)+c
   if v:out[ex]=v
   elif ex in out:del out[ex]
  return out
 def mul(a,b):
  out={}
  for x,c in a.items():
   for y,d in b.items():
    e=tuple(xx+yy for xx,yy in zip(x,y));out[e]=out.get(e,fz)+c*d
  return {ex:c for ex,c in out.items()if c}
 def mono(indices):
  if indices not in cache:
   out={zero:fo}
   for i in indices:out=mul(out,linear[i])
   cache[indices]=out
  return cache[indices]
 def restricted(q):
  groups={}
  for ex,c in q.to_dict().items():
   inds=tuple(i for i in range(12)for _ in range(int(ex[i])));groups.setdefault(inds,{})[(int(ex[12]),)]=c
  out={}
  for inds,co in groups.items():
   cc=GaussianMultivariateFraction(F,fc.from_dict(co),fc.constant(0),fc.constant(1),False);add(out,{ex:cc*v for ex,v in mono(inds).items()})
  return out
 qs=[restricted(q)for q in model['normalized_Q']];pp=restricted(model['normalized_P']);columns=[mul(q,Z[j])for q in qs for j in range(6)];mons=sorted({ex for q in columns+[pp]for ex in q});assert len(mons)==56
 co=[GaussianMultivariateFraction(F,fmpq_mpoly(v['n'],fc),fc.constant(0),fmpq_mpoly(v['d'],fc),True)for v in literal['cubic_coefficients']];assert len(co)==90 and all(not c.imag for c in co)
 assert all(sum((columns[j].get(ex,fz)*co[j]for j in range(90)),fz)==pp.get(ex,fz)for ex in mons)
 def uni(p):return fmpq_poly([p.to_dict().get((j,),0)for j in range(max(0,int(p.degrees()[0]))+1)])
 dens=[uni(v.den)for row in L for v in row]+[uni(v.den)for v in co]
 return dens,{'all56_cubic_coefficient_rows_zero':True,'columns':90,'linear_conditions_pivot_columns':piv}


def verify_H_regular_membership(model,parent,reg):
 st=time.monotonic();poly=lambda cs:fmpq_poly([fmpq(c)for c in cs]);H=fmpq_poly([-312,-106,61]);D=poly(parent['D_coefficients']);T=[[(poly(v['n']),poly(v['d']))for v in row]for row in reg['row_transform']];U=fmpq_poly([1]);F=GaussianMultivariateFunctionField(S.Symbol('tau'));fc=F.context
 def pol(cs):return fc.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)if fmpq(c)})
 def func(v):return GaussianMultivariateFraction(F,pol(v['n']),fc.constant(0),pol(v['d']),True)
 oldL=[[func(v)for v in row]for row in parent['linear_forms']];newL=[[func(v)for v in row]for row in reg['linear_forms']];tf=[[func(v)for v in row]for row in reg['row_transform']]
 assert len(tf)==len(newL)==6 and all(len(row)==6 for row in tf)
 assert all(sum((tf[i][j]*oldL[j][k]for j in range(6)),F.zero)==newL[i][k]for i in range(6)for k in range(12))
 for row in T:
  for n,d in row:U=(U//U.gcd(d))*d
 W=[[(U//d)*n for n,d in row]for row in T];newD=D*U;common=newD;NN=[]
 for row in parent['numerators']:
  a=[poly(cs)for cs in row];new=[sum((a[k]*W[i][k]for k in range(6)),fmpq_poly([]))for i in range(6)]
  for p in new:common=common.gcd(p)
  NN.append(new)
 newD//=common;NN=[[p//common for p in row]for row in NN];assert newD.gcd(H).degree()==0
 literal={'D_coefficients':list(map(str,newD.coeffs())),'expected_D_degree':newD.degree(),'expected_max_numerator_degree':max(p.degree()for row in NN for p in row),'selected_source_columns':parent['selected_source_columns'],'numerators':[[list(map(str,p.coeffs()))for p in row]for row in NN],'linear_forms':reg['linear_forms'],'pivot_columns':reg['pivot_columns']}
 DD,large=verify_refined_linear_identities(model,literal);dens,small=verify_refined_cubic_identity(model,reg)
 assert all(d.gcd(H).degree()==0 for d in dens)
 return {'all_H_roots_excluded':True,'exact_row_transformation':True,'H_cancelled_from_original_memberships':True,'all_original_rows_rechecked_after_cancellation':large,'all_cubic_rows_rechecked':small,'seconds':time.monotonic()-st}

def verify_rational_closed_point(model,literal):
 st=time.monotonic();at=fmpq(literal['tau']);assert at in [fmpq(-4),fmpq(-16,7)];cols=literal['selected_source_columns'];assert len(cols)==len(set(cols))==1122;L=fmpq_mat([[fmpq(c)for c in row]for row in literal['linear_forms']]);Y=fmpq_mat([[fmpq(c)for c in row]for row in literal['Y']]);assert L.nrows()==6 and L.ncols()==12 and Y.nrows()==1122 and Y.ncols()==6
 mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;wh={ex:i for i,ex in enumerate(mons)};A=fmpq_mat(1365,1122);B=fmpq_mat(1365,12);tc=model['tc']
 def vec(q):
  out={}
  for ex,c in q.to_dict().items():
   k=wh[ex[:12]];out[k]=out.get(k,fmpq(0))+c*at**int(ex[12])
  return out
 for j,k in enumerate(cols):
  assert 0<=k<1665
  for i,c in vec(model['normalized_sources'][k]).items():A[i,j]=c
 for j in range(12):
  for i,c in vec(model['normalized_P']*tc.gen(j)).items():B[i,j]=c
 assert A*Y==B*L.transpose();piv=literal['linear_pivot_columns'];free=[j for j in range(12)if j not in piv];assert free==literal['linear_free_columns']and len(piv)==6
 assert all(L[i,j]==int(i==k)for k,j in enumerate(piv)for i in range(6));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(j)for j in range(6)));W=ctx.gens();zero=ctx.constant(0);images=[(-sum((L[piv.index(k),j]*W[free.index(j)]for j in free),zero)if k in piv else W[free.index(k)])for k in range(12)]
 def restricted(q):
  out=zero
  for ex,c in q.to_dict().items():
   term=ctx.constant(c*at**int(ex[12]))
   for i,e in enumerate(ex[:12]):
    if e:term*=images[i]**int(e)
   out+=term
  return out
 qs=[restricted(q)for q in model['normalized_Q']];pp=restricted(model['normalized_P']);co=list(map(fmpq,literal['cubic_coefficients']));assert len(co)==90;assert pp==sum((co[6*a+j]*qs[a]*W[j]for a in range(15)for j in range(6)),zero)
 # The monic six linear equations lift the restricted identity; multiplying
 # by P and using the full-row P*L memberships proves P^2 in the original ideal.
 return {'tau':str(at),'all1365_rows_six_PL_memberships':True,'all56_cubic_coefficients_exact':True,'P_squared_in_original_necessary_ideal':True,'seconds':time.monotonic()-st}

def verify_tau2_candidate_growth(model,literal):
 from exact_number_field_polynomial import NumberFieldPolynomial
 st=time.monotonic();m=model;mod=fmpq_poly([1,0,0,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);o=fmpq_poly([1]);xi=fmpq_poly([0,1]);ii=xi**2;tt=(xi-xi**3)%mod;assert tt*tt%mod==o*2 and ii*ii%mod==-o
 lit=literal;LL=[[fmpq(c)for c in row]for row in lit['linear_forms']];weights=m['weights'];rows=[]
 def rref(a,n):
     a=[row[:]for row in a];rank=0;piv=[]
     for j in range(n):
         hit=next((i for i in range(rank,len(a))if a[i][j]),None)
         if hit is None:continue
         a[rank],a[hit]=a[hit],a[rank];iv=nf.iv(a[rank][j]);a[rank]=[(c*iv)%mod for c in a[rank]]
         for i in range(len(a)):
             if i!=rank and a[i][j]:
                 c=a[i][j];a[i]=[(x-c*y)%mod for x,y in zip(a[i],a[rank])]
         piv.append(j);rank+=1
         if rank==len(a):break
     return a[:rank],piv
 for sign in [1,-1]:
     begin=time.monotonic();rho=o+sign*ii;Z=[z]*12;Z[10]=rho;Z[11]=o;Z[7]=rho/2;Z[8]=(rho+o)/6;Z[9]=(rho+2*o)/6
     for i in range(4):Z[i]=-sum((Z[j]*LL[i][j]for j in range(4,12)),z)%mod
     V=[v*tt**b%mod for v,b in zip(Z,weights)]
     def ev(q):
         out=z
         for ex,c in q.to_dict().items():
             term=fmpq_poly([c])*tt**int(ex[12])%mod
             for i,e in enumerate(ex[:12]):
                 if e:term=term*V[i]**int(e)%mod
             out=(out+term)%mod
         return out
     CC=[[ev(q)for q in row]for row in m['C']];P=ev(m['P']);assert P
     assert all(not ev(q)for q in m['Q']) and all(not ev(q)for q in m['sources'][1170:])
     frame=[[z]*12 for _ in range(16)]
     for j,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,3*o),(2,3*o/2),(8,3*o/2),(6,tt/2),(9,tt/2)]]):
         for at,c in entries:frame[at][j]=c
     for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
     rels=[[sum((frame[w][j]*CC[j][col]for j in range(12)),z)%mod for w in range(16)]for col in range(6)];rels,pivs=rref(rels,16);assert len(pivs)==6
     report={'sign':sign,'rho_coefficients':list(map(str,rho.coeffs())),'V_coefficients':[list(map(str,v.coeffs()))for v in V],'P_coefficients':list(map(str,P.coeffs())),'relations':[[list(map(str,c.coeffs()))for c in row]for row in rels],'dimensions':{}}
     for degree in [3,4,5]:
         dim=4**degree;nrows=6*(degree-1)*4**(degree-2);A=fmpq_mat(4*nrows,4*dim);k=0
         for rel in rels:
             for shift in range(degree-1):
                 for before in itertools.product(range(4),repeat=shift):
                     for after in itertools.product(range(4),repeat=degree-2-shift):
                         vec={}
                         for ab,c in enumerate(rel):
                             if not c:continue
                             word=before+divmod(ab,4)+after;ix=0
                             for a in word:ix=4*ix+a
                             vec[ix]=c
                         for e in range(4):
                             for ix,c in vec.items():
                                 q=c*xi**e%mod
                                 for j,co in enumerate(q.coeffs()):A[4*k+e,4*ix+j]=co
                         k+=1
         assert k==nrows;rank=A.rank();assert rank%4==0;hh=dim-rank//4;report['dimensions'][str(degree)]=hh;print('EXACT_TAU2_CANDIDATE_HILBERT',sign,degree,hh,'QQrank',rank,'seconds',time.monotonic()-begin,flush=True)
         if hh!=[0,0,0,20,35,56][degree]:break
     assert report['dimensions']=={'3':20,'4':37};report['seconds']=time.monotonic()-begin;rows.append(report)
 return {'status':'EXACT_TAU2_CANDIDATE_GROWTH_COMPUTATION','field_modulus':list(map(str,mod.coeffs())),'candidates':rows,'seconds':time.monotonic()-st}

def verify_tau2_necessary_exhaustion(model,literal,lifts):
 st=time.monotonic();L=fmpq_mat([[fmpq(c)for c in row]for row in literal['linear_forms']]);Y=fmpq_mat([[fmpq(c)for c in row]for row in literal['Y']]);cols=literal['selected_source_columns'];assert len(cols)==len(set(cols))==1120 and L.nrows()==4 and L.ncols()==12 and Y.nrows()==1120 and Y.ncols()==4
 mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;wh={ex:i for i,ex in enumerate(mons)};A=fmpq_mat(1365,1120);B=fmpq_mat(1365,12);tc=model['tc']
 def vec(q):
  out={}
  for ex,c in q.to_dict().items():
   i=wh[ex[:12]];out[i]=out.get(i,fmpq(0))+c*2**int(ex[12])
  return out
 for j,k in enumerate(cols):
  assert 0<=k<1665
  for i,c in vec(model['normalized_sources'][k]).items():A[i,j]=c
 for j in range(12):
  for i,c in vec(model['normalized_P']*tc.gen(j)).items():B[i,j]=c
 assert A*Y==B*L.transpose();assert all(L[i,j]==int(i==j)for i in range(4)for j in range(4))
 ctx=fmpq_mpoly_ctx.get(('s',)+tuple('w'+str(j)for j in range(8)));sv,*W=ctx.gens();zero=ctx.constant(0);images=[-sum((L[i,j]*W[j-4]for j in range(4,12)),zero)for i in range(4)]+W
 def restrict(q):
  out=zero
  for ex,c in q.to_dict().items():
   term=ctx.constant(c*2**int(ex[12]))
   for i,e in enumerate(ex[:12]):
    if e:term*=images[i]**int(e)
   out+=term
  return out
 Q=[restrict(q)for q in model['normalized_Q']];P=restrict(model['normalized_P']);I=Q+[ctx.constant(1)-sv*P]
 targets=[6*W[5]-W[6]-2*W[7],6*W[4]-W[6]-W[7],2*W[3]-W[6],W[2],W[1],W[0],W[6]**2-2*W[6]*W[7]+2*W[7]**2]
 assert list(ctx.names())==lifts['variables']and len(lifts['lift_coefficients'])==7
 for target,text,cs in zip(targets,lifts['necessary_polynomials'],lifts['lift_coefficients']):
  assert fmpq_mpoly(text,ctx)==target and len(cs)==16
  assert sum((g*fmpq_mpoly(c,ctx)for g,c in zip(I,cs)),zero)==target
 small=fmpq_mpoly_ctx.get(('r','v'));r,v=small.gens();zz=small.constant(0);p2=P.compose(zz,zz,zz,zz,r/2,(r+v)/6,(r+2*v)/6,r,v);q=r*r-2*r*v+2*v*v;quot,rem=divmod(p2-fmpq(8,27)*v*v*(r-2*v),q);assert not rem
 return {'all1365_rows_four_original_PL_memberships':True,'seven_exact_necessary_ideal_lifts_recomputed':True,'Q15_plus_Punit_used_for_reduced_exhaustion':True,'candidate_ratios':'r/v=1+i or 1-i; v invertible','projective_candidate_count':2,'both_candidates_growth_checked_separately':True,'seconds':time.monotonic()-st}

def verify_triple_cubic_all_closed_exclusion(root,literal):
 st=time.monotonic();root=Path(root);model=build_triple_tau_original_model(root);parent=json.load(gzip.open(root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_finite_open_exclusion_witness.json.gz','rt'));second=literal['second_membership'];D2,large=verify_refined_linear_identities(model,second);D1=fmpq_poly([fmpq(c)for c in parent['D_coefficients']]);dens1,small1=verify_refined_cubic_identity(model,parent);alt={'linear_forms':parent['linear_forms'],'cubic_coefficients':literal['second_cubic_coefficients']};dens2,small2=verify_refined_cubic_identity(model,alt)
 def lcm(ds):
  out=fmpq_poly([1])
  for d in ds:out=(out//out.gcd(d))*d
  return out
 def rad(d):return d//d.gcd(d.derivative())
 x=fmpq_poly([0,1]);H=fmpq_poly([-312,-106,61]);common_linear=rad(D1.gcd(D2));common_cubic=rad(lcm(dens1).gcd(lcm(dens2)));expected=x*(x-2)*(x-4)*H;assert (expected%common_linear)==0 and common_linear.degree()==5;assert (x*H)%common_cubic==0
 # Linear and cubic certificates form independent two-chart covers.
 # Their uncovered locus is contained in {tau=0,2,4} union V(H).
 combined=rad(lcm([common_linear,common_cubic,x,x-4]));assert combined/combined.leading_coefficient()==expected/expected.leading_coefficient()
 hclosed=verify_H_regular_membership(model,parent,literal['H_regular']);points=[verify_rational_closed_point(model,p)for p in literal['rational_points']];tau2=verify_tau2_necessary_exhaustion(model,literal['tau2_linear'],literal['tau2_lifts']);growth=verify_tau2_candidate_growth(model,literal['tau2_linear'])
 boundary=json.load(open(root/'certificates/scalar_quarter_two_point_balanced_nondeg_form_I_tzero_all_closed_classification_certificate.json'));assert boundary['status']=='PASS_ENTIRE_FIRST_I_TZERO_ALL_CLOSED_AS_CLASSIFICATION_AND_EXISTENCE_IFF_DELTA_NONZERO'
 assert 3**2*3**2-4*3**3-4*3**3+18*3*3-27==0
 return {'status':'PASS_TRIPLE_CUBIC_ALL_CLOSED_NO_AS_WITH_EXHAUSTIVE_TAU2_GROWTH_OBSTRUCTION','second_full_original_polynomial_memberships':large,'original_cubic':small1,'second_cubic':small2,'common_linear_exception_coefficients':list(map(str,common_linear.coeffs())),'common_cubic_exception_coefficients':list(map(str,common_cubic.coeffs())),'remaining_open_cover_exception_degree':5,'H_all_closed':hclosed,'additional_rational_closed_checks':points,'tau2_exhaustion':tau2,'tau2_growth':growth,'tau0_excluded_by_pinned_all_closed_tzero_theorem':True,'tau4_outside_balanced_nondegenerate_stratum':True,'all_closed_triple_cubic_AS_absence':True,'all_closed_triple_cubic_candidate_emptiness_claimed':False,'scope':'Allclosed firstI x³=y³27,xy9,t²!=4, both scalar Nak signs: NO AS algebras. On tau!=0,2,4 all original Punit/rank6 candidates empty; at tau2 exactly two projective candidates with A4=37.','full_AS4_complete':False,'seconds':time.monotonic()-st}
