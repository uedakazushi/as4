"""Full original-candidate exhaustion and growth at a double-cubic coefficient point."""
from pathlib import Path
import json,time,itertools,functools,math
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
from exact_number_field_polynomial import NumberFieldPolynomial
from flint import fmpq_mat
import gzip

def build_double_cubic_point_model(root):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qd=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));V=ctx.gens()[:12];t=ctx.gens()[12];z=ctx.constant(0);o=ctx.constant(1);images=list(V)+[ctx.constant(fmpq(5)),ctx.constant(fmpq(17,4)),t]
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

def fresh_double_cubic_kernel(root):
 d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());a,b,c,dd=Y;t=S.Symbol('t',real=True);x,y=S.symbols('x y');m=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*b+c*c+5*a*a+S.Rational(17,4)*a*c+t*b*c],(t,),());assert m['uniform_constraint_rank']==54 and m['kernel'].cols==12
 N=S.Matrix([[S.sympify(v.replace('^','**')).subs({x:5,y:S.Rational(17,4),S.Symbol('t'):t})for v in row]for row in d['global_kernel_numerator']]);assert (m['kernel']*N[m['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12);assert N[d['compact_free_rows'],:]==S.eye(12)
 return {'all_t_full_kernel_dimension':12,'constant_unit_pivots':54,'global_N_is_full_kernel_at_every_t':True,'free_rows':m['free_rows'],'pivot_columns':m['unit_pivot_columns']}


def verify_double_point_growth(model,literal):
 st=time.monotonic();m=model;lit=literal["components"];q=fmpq_poly([fmpq(c)for c in lit['univariate_polynomial_coefficients']]);nf=NumberFieldPolynomial(q);zz=fmpq_poly([]);oo=fmpq_poly([1]);kk=fmpq_poly([0,1]);u=S.Symbol('u');sq=sum(S.Rational(str(c))*u**j for j,c in enumerate(q.coeffs()));assert S.Poly(sq,u,extension=S.I).is_irreducible
 small=fmpq_mpoly_ctx.get(('r','z'));r,z=small.gens();rp=fmpq_mpoly(lit['w4_polynomial'],small);dd=rp.to_dict();assert all(a==0 for a,b in dd);R=fmpq_poly([dd.get((0,j),0)for j in range(max(b for a,b in dd)+1)])%q;ws=[zz]*7;ws[4]=R;ws[5]=kk;ws[6]=oo;cx=fmpq_mpoly_ctx.get(('s',)+tuple('w'+str(i)for i in range(7)))
 for text in lit['linear_conditions']:
     poly=fmpq_mpoly(text,cx);terms=poly.to_dict();hit=next(j for j in range(4)if any(e[j+1]for e in terms));leading=fmpq(0);rest=zz
     for ex,c in terms.items():
         assert sum(ex)==1 and ex[0]==0;k=next(j for j in range(7)if ex[j+1])
         if k==hit:leading+=c
         else:rest+=ws[k]*c
     ws[hit]=-rest/leading%q
 point=literal["point"];L=[[fmpq(c)for c in row]for row in point['linear_forms']];piv=point['linear_pivot_columns'];free=point['linear_free_columns'];assert len(piv)==5 and len(free)==7;Z=[zz]*12
 for k,v in zip(free,ws):Z[k]=v
 for i,k in enumerate(piv):Z[k]=-sum((Z[j]*L[i][j]for j in free),zz)%q
 V=[v*3**b%q for v,b in zip(Z,m['weights'])]
 def ev(poly):
     out=zz
     for ex,c in poly.to_dict().items():
         term=fmpq_poly([c*3**int(ex[12])])
         for j,e in enumerate(ex[:12]):
             if e:term=term*V[j]**int(e)%q
         out=(out+term)%q
     return out
 CC=[[ev(p)for p in row]for row in m['C']]
 @functools.cache
 def pf(ix):
     if not ix:return oo
     return sum(((-1)**(j+1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zz)%q
 P=pf(tuple(range(6)));assert P and all(not ev(p)for p in m['Q']);assert all(not pf(ix)for ix in itertools.combinations(range(12),8));print('ALL_FOUR_CONJUGATE_ORIGINAL_CANDIDATES_PUNIT_RANK6_VERIFIED',time.monotonic()-st,flush=True)
 # Gaussian pair arithmetic over the irreducible quartic field.
 class E:
     __slots__=('a','b')
     def __init__(self,a=zz,b=zz):self.a=a if isinstance(a,fmpq_poly)else fmpq_poly([a]);self.b=b if isinstance(b,fmpq_poly)else fmpq_poly([b])
     def __bool__(self):return bool(self.a or self.b)
     def __add__(self,v):
         if not isinstance(v,E):v=E(v)
         return E(self.a+v.a,self.b+v.b)
     __radd__=__add__
     def __neg__(self):return E(-self.a,-self.b)
     def __mul__(self,v):
         if not isinstance(v,E):v=E(v)
         return E((self.a*v.a-self.b*v.b)%q,(self.a*v.b+self.b*v.a)%q)
     __rmul__=__mul__
 zero=E();one=E(1);ii=E(0,1);frame=[[zero]*12 for _ in range(16)]
 for j,entries in enumerate([[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,fmpq(1,2)),(13,fmpq(1,2)),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,1),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,1),(10,1),(0,5),(2,fmpq(17,8)),(8,fmpq(17,8)),(6,fmpq(3,2)),(9,fmpq(3,2))]]):
     for at,c in entries:frame[at][j]=E(c)
 for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
 rels=[[sum((frame[w][j]*E(CC[j][col])for j in range(12)),zero)for w in range(16)]for col in range(6)]
 for rel in rels:
     den=math.lcm(*(int(c.denominator)for v in rel for p in [v.a,v.b]for c in p.coeffs()));content=math.gcd(*(int(c*den)for v in rel for p in [v.a,v.b]for c in p.coeffs()));scale=fmpq(den,content)
     for j,v in enumerate(rel):rel[j]=E(v.a*scale,v.b*scale)
 result={}
 for degree in [3,4]:
     begin=time.monotonic();dim=4**degree;nrows=6*(degree-1)*4**(degree-2);A=fmpq_mat(8*nrows,8*dim);k=0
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
                     for e in range(8):
                         basis=E(kk**e if e<4 else zz,kk**(e-4)if e>=4 else zz)
                         for ix,c in vec.items():
                             v=c*basis
                             for j,co in enumerate(v.a.coeffs()):A[8*k+e,8*ix+j]=co
                             for j,co in enumerate(v.b.coeffs()):A[8*k+e,8*ix+4+j]=co
                     k+=1
     assert k==nrows;rank=A.rank();assert rank%8==0;hh=dim-rank//8;result[str(degree)]=hh;print('EXACT_ALL_FOUR_DOUBLE_CANDIDATES_HILBERT',degree,hh,'QQrank',rank,'seconds',time.monotonic()-begin,flush=True)
 report={'status':'PASS_EXACT_FOUR_DOUBLE_ROOT_CANDIDATES_GROWTH_A4_37','field_modulus':list(map(str,q.coeffs())),'Gaussian_extension_irreducible':True,'x':'5','y':'17/4','t':'3','V_coefficients':[list(map(str,v.coeffs()))for v in V],'hilbert_dimensions':result,'seconds':time.monotonic()-st}
 assert result=={'3':20,'4':37}
 return report

def verify_double_point_exhaustion(model,literal):
 st=time.monotonic();point=literal['point'];components=literal['components'];lifts=literal['lifts'];cols=point['selected_source_columns'];L=fmpq_mat([[fmpq(c)for c in row]for row in point['linear_forms']]);Y=fmpq_mat([[fmpq(c)for c in row]for row in point['Y']]);assert len(cols)==len(set(cols))==1128 and L.nrows()==5 and L.ncols()==12 and Y.nrows()==1128 and Y.ncols()==5
 mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;wh={ex:i for i,ex in enumerate(mons)};A=fmpq_mat(1365,1128);B=fmpq_mat(1365,12);tc=model['tc']
 def vec(q):
  out={}
  for ex,c in q.to_dict().items():
   i=wh[ex[:12]];out[i]=out.get(i,fmpq(0))+c*9**int(ex[12])
  return out
 for j,k in enumerate(cols):
  assert 0<=k<1665
  for i,c in vec(model['normalized_sources'][k]).items():A[i,j]=c
 for j in range(12):
  for i,c in vec(model['normalized_P']*tc.gen(j)).items():B[i,j]=c
 assert A*Y==B*L.transpose();assert point['linear_pivot_columns']==list(range(5))and point['linear_free_columns']==list(range(5,12));assert all(L[i,j]==int(i==j)for i in range(5)for j in range(5))
 ctx=fmpq_mpoly_ctx.get(('s',)+tuple('w'+str(j)for j in range(7)));sv,*W=ctx.gens();zero=ctx.constant(0);images=[-sum((L[i,j]*W[j-5]for j in range(5,12)),zero)for i in range(5)]+W
 def restrict(q):
  out=zero
  for ex,c in q.to_dict().items():
   term=ctx.constant(c*9**int(ex[12]))
   for i,e in enumerate(ex[:12]):
    if e:term*=images[i]**int(e)
   out+=term
  return out
 qs=[restrict(q)for q in model['normalized_Q']];pp=restrict(model['normalized_P']);pfs=[restrict(q)for q in model['normalized_sources'][1170:]];unique=[];seen=set()
 for q in qs+pfs:
  if q:
   q/=q.leading_coefficient();key=str(q)
   if key not in seen:unique.append(q);seen.add(key)
 assert len(unique)==510;I=unique+[ctx.constant(1)-sv*pp];targets=[fmpq_mpoly(s,ctx)for s in components['source_GB_polynomials']];assert len(targets)==7 and len(lifts['sparse_lift_coefficients'])==7
 assert list(ctx.names())==lifts['variables']and lifts['source_generator_count']==511
 for target,text,co in zip(targets,lifts['necessary_polynomials'],lifts['sparse_lift_coefficients']):
  assert fmpq_mpoly(text,ctx)==target;assert len({v['index']for v in co})==len(co);assert all(0<=v['index']<511 for v in co)
  assert sum((I[v['index']]*fmpq_mpoly(v['coefficient'],ctx)for v in co),zero)==target
 small=fmpq_mpoly_ctx.get(('r','z'));r,z=small.gens();zz=small.constant(0);one=small.constant(1);hom=[p.compose(zz,zz,zz,zz,zz,r,z,zz)for p in targets[4:]];c3=hom[2].to_dict().get((0,3),0);assert c3 and hom[2]==c3*z**3;c2=hom[1].to_dict().get((2,0),0);assert c2 and hom[1].compose(r,zz)==c2*r*r
 # The first four equations then force every w_i to vanish at w6=0,
 # contradicting Punit. This proves the projective chart is exhaustive.
 for p in targets[:4]:
  d=p.to_dict();assert all(sum(ex)==1 and not ex[0]for ex in d);hit=[j for j in range(4)if any(ex[j+1]for ex in d)];assert len(hit)==1
 assert sorted(next(j for j in range(4)if any(ex[j+1]for ex in p.monoms()))for p in targets[:4])==list(range(4))
 qs2=[p.compose(zz,zz,zz,zz,zz,r,z,one)for p in targets[4:]];R=fmpq_mpoly(components['w4_polynomial'],small);assert not qs2[2].compose(R,z);polys=[]
 for p in qs2[:2]:
  dd=p.compose(R,z).to_dict();assert all(a==0 for a,b in dd);polys.append(fmpq_poly([dd.get((0,j),0)for j in range(max(b for a,b in dd)+1)]))
 g,u,v=polys[0].xgcd(polys[1]);assert u*polys[0]+v*polys[1]==g;expected=fmpq_poly([fmpq(c)for c in components['univariate_polynomial_coefficients']]);assert g==expected and g.degree()==4 and g.gcd(g.derivative()).degree()==0
 return {'all1365_rows_five_original_PL_memberships':True,'seven_necessary_ideal_lifts_exact':True,'original_restricted_source_generators':510,'saturated_projective_chart_exhaustive':True,'projective_closed_candidate_count':4,'exact_quartic_Bezout_and_R_polynomial':True,'seconds':time.monotonic()-st}

def verify_double_cubic_t3_point_exclusion(root,literal):
 st=time.monotonic();kernel=fresh_double_cubic_kernel(root);model=build_double_cubic_point_model(root);exhaustion=verify_double_point_exhaustion(model,literal);growth=verify_double_point_growth(model,literal)
 return {'status':'PASS_DOUBLE_CUBIC_T3_POINT_ALL_CANDIDATES_NON_AS_A4_37','coefficient_point':['5','17/4','3'],'full_cyclic_kernel':kernel,'exhaustion':exhaustion,'growth':growth,'original_projective_candidate_count':4,'all_candidates_have_A4_dimension':37,'all_candidates_non_AS':True,'both_Nakayama_signs':True,'normalizer_orbit_noAS':'xy85/4,t²9,(x³,y³)=(125,4913/64)or(4913/64,125); twelve coefficient points','all_double_root_coefficient_values_classified':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
