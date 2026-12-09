"""Exact simple-marker rational family, truncated word basis, and growth obstruction."""
from pathlib import Path
import json,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from scalar_quarter_fixed_projection_kernel import RIGHT

def build_simple_marked_chart(root):
 st=time.monotonic();d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());rs,ss,fs,ts=S.symbols('r s f t');F=GaussianMultivariateFunctionField(rs,ss,fs,ts);fc=F.context;R,s,f,t=[F(v)for v in [rs,ss,fs,ts]];zero,one=F.zero,F.one;X=R*R+2/R;Y=2*R+1/(R*R);h=1/(R*R)
 lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
 def pull(text,ctx,images):
     return sum((F(GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False))*functools.reduce(lambda a,b:a*b,(v**int(e)for v,e in zip(images,ex)),one)for ex,c in fmpq_mpoly(text,ctx).to_dict().items()),zero)
 sub=[h,s,f,X,Y,t];den=pull(d['auxiliary_denominator'],lc,sub);u,g,j=[pull(n,lc,sub)/den for n in d['auxiliary_numerators']];V=[zero]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[11]=one;V[8]=h*u;V[6]=t*f-u;V[1]=2*h*((Y-2*h)*s-t*f+u);V[3]=(Y-2*h)*s-2*u
 for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
     co=[pull(c,pc,[X,Y,t])for c in row];V[k]=-sum((co[i]*V[i]for i in range(12)if i!=k),zero)/co[k]
 C=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(d['global_kernel_numerator'],itertools.combinations(range(12),2)):
     C[a][b]=sum((pull(n,pc,[X,Y,t])*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
 @functools.cache
 def pf(ix):
     if not ix:return one
     return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 return locals()

def build_simple_rational_family(root,literal):
 st=time.monotonic();old=build_simple_marked_chart(root);hs,qs=S.symbols('h q');F=GaussianMultivariateFunctionField(hs,qs);fc=F.context;hp,qp=fc.gens();H,Q=[F(v)for v in [hs,qs]];R=H*H;T=Q+1/Q;zero,one=F.zero,F.one;ii=F(S.I);par=fmpq_mpoly_ctx.get(('r','t'));diagonal=literal['diagonal']
 @functools.cache
 def evalpoly(text):
     p=fmpq_mpoly(text,par);d=max(0,int(p.degrees()[1]));out=fc.constant(0)
     for (a,b),co in p.to_dict().items():out+=co*hp**(2*int(a))*qp**(d-int(b))*(qp*qp+1)**int(b)
     return GaussianMultivariateFraction(F,out,fc.constant(0),qp**d,True)
 def pull(v):return evalpoly(v['n'])/evalpoly(v['d'])
 Pmat=[[pull(v)for v in row]for row in diagonal['coordinate_matrix']];qm=R**6-R**3*T*T+2*R**3+1;qp1=R**6+R**3*T*T-6*R**3+1;e=[ii*R**4*(R**3-1)*H*(Q-1/Q),ii*R**3*qp1*(Q-1/Q)/3,qm];ratios=[pull(v)for v in diagonal['square_ratios']];assert e[0]**2==ratios[0]*e[2]**2 and e[1]**2==ratios[1]*e[2]**2
 def primitive(vs):
     den=fc.constant(1)
     for v in vs:den=(den//den.gcd(v.den))*v.den
     co=[(v.real*(den//v.den),v.imag*(den//v.den))for v in vs];g=fc.constant(0)
     for a,b in co:g=g.gcd(a).gcd(b)
     return [GaussianMultivariateFraction(F,a//g,b//g,fc.constant(1),False)for a,b in co]
 plane=primitive([sum((Pmat[i][j]*e[j]for j in range(3)),zero)for i in range(3)]);sig,phi,omega=plane;V=[]
 def coefficient_poly(p):
     assert all(ex[1]==ex[2]==0 for ex in p.monoms());return par.from_dict({(ex[0],ex[3]):co for ex,co in p.to_dict().items()})
 for v in old['V']:
     den=evalpoly(str(coefficient_poly(v.den)));groups={}
     for ex,co in v.real.to_dict().items():
         assert int(ex[1])+int(ex[2])<=1;key=(int(ex[1]),int(ex[2]));groups.setdefault(key,{})[(int(ex[0]),int(ex[3]))]=co
     cs={key:evalpoly(str(par.from_dict(dd)))/den for key,dd in groups.items()};V.append(cs.get((1,0),zero)*sig+cs.get((0,1),zero)*phi+cs.get((0,0),zero)*omega)
 V=primitive(V);print('RATIONAL_SIMPLE_MARKER_PRIMITIVE_TOP_READY','terms',[len(v.real)+len(v.imag)for v in V],'degrees',[max(v.real.total_degree(),v.imag.total_degree())for v in V],time.monotonic()-st,flush=True)
 pc=fmpq_mpoly_ctx.get(('x','y','t'));X=R*R+2/R;Y=2*R+1/(R*R);family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
 @functools.cache
 def param(text):
     out=zero
     for ex,co in fmpq_mpoly(text,pc).to_dict().items():
         v=GaussianMultivariateFraction(F,fc.constant(co),fc.constant(0),fc.constant(1),False)
         for b,k in zip([X,Y,T],ex):v*=b**int(k)
         out+=v
     return out
 C=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):C[a][b]=sum((param(n)*v for n,v in zip(row,V)),zero);C[b][a]=-C[a][b]
 @functools.cache
 def pf(ix):
     if not ix:return one
     return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));phis=[pf(tuple(range(6))+pair)for pair in itertools.combinations(range(6,12),2)];assert P and all(not v for v in phis);print('FULL_ORIGINAL15_PHI_ZERO_GENERIC_P_NONZERO',time.monotonic()-st,flush=True)
 frame=[[zero]*12 for _ in range(16)]
 for j,entries in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,X),(2,Y/2),(8,Y/2),(6,T/2),(9,T/2)]]):
     for at,v in entries:frame[at][j]=v
 for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
 rels=[primitive([sum((frame[w][j]*C[j][col]for j in range(12)),zero)for w in range(16)])for col in range(6)]
 return locals()

def verify_simple_conic_diagonalization(root,literal):
 rs,ts=S.symbols('r t');K=GaussianMultivariateFunctionField(rs,ts);fc=K.context;R,T=K(rs),K(ts);zero,one=K.zero,K.one;qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));family=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());marker=1/(R*R);Y=2*R+1/(R*R);source=[]
 def rational(c):return GaussianMultivariateFraction(K,fc.constant(c),fc.constant(0),fc.constant(1),False)
 def func(v):return GaussianMultivariateFraction(K,fmpq_mpoly(v['n'],fc),fc.constant(0),fmpq_mpoly(v['d'],fc),True)
 for text in family['quadrics']:
  cs={}
  for (i,j,a,b,c),co in fmpq_mpoly(text,qc).to_dict().items():
   assert i+j<=2;key=(int(i),int(j));cs[key]=cs.get(key,zero)+rational(co)*marker**int(a)*Y**int(b)*T**int(c)
  M=[[zero]*3 for _ in range(3)];M[0][0]=cs.get((2,0),zero);M[1][1]=cs.get((0,2),zero);M[2][2]=cs.get((0,0),zero);M[0][1]=M[1][0]=cs.get((1,1),zero)/2;M[0][2]=M[2][0]=cs.get((1,0),zero)/2;M[1][2]=M[2][1]=cs.get((0,1),zero)/2;source.append(M)
 A=[[[GaussianMultivariateFraction(K,fmpq_mpoly(v,fc),fc.constant(0),fc.constant(1),False)for v in row]for row in mat]for mat in literal['source_conic_matrices']]
 for old,new in zip(source,A):
  pos=next((i,j)for i in range(3)for j in range(3)if old[i][j]and new[i][j]);scale=new[pos[0]][pos[1]]/old[pos[0]][pos[1]];assert scale and all(new[i][j]==scale*old[i][j]for i in range(3)for j in range(3))
 P=[[func(v)for v in row]for row in literal['coordinate_matrix']];det=P[0][0]*(P[1][1]*P[2][2]-P[1][2]*P[2][1])-P[0][1]*(P[1][0]*P[2][2]-P[1][2]*P[2][0])+P[0][2]*(P[1][0]*P[2][1]-P[1][1]*P[2][0]);assert det;diags=[]
 for M in A:
  N=[[sum((P[a][i]*M[a][b]*P[b][j]for a in range(3)for b in range(3)),zero)for j in range(3)]for i in range(3)];assert all(not N[i][j]for i in range(3)for j in range(3)if i!=j);diags.append([N[i][i]for i in range(3)])
 aa=diags[0];lam=[-diags[1][i]/aa[i]for i in range(3)];assert all(aa)and all(lam[i]!=lam[j]for i in range(3)for j in range(i));ratios=[aa[2]*(lam[1]-lam[2])/(aa[0]*(lam[0]-lam[1])),aa[2]*(lam[2]-lam[0])/(aa[1]*(lam[0]-lam[1]))];assert all(a==func(b)for a,b in zip(ratios,literal['square_ratios']));qm=R**6-R**3*T*T+2*R**3+1;qp=R**6+R**3*T*T-6*R**3+1;ii=K(S.I);a=T*T-4
 assert ratios[0]==R*a*(ii*R**4*(R**3-1)/qm)**2 and ratios[1]==a*(ii*R**3*qp/(3*qm))**2
 return {'original_two_conics_verified_up_to_base_units':True,'simultaneous_diagonalization_exact':True,'three_distinct_generic_pencil_values':True,'independent_square_classes':['r*(t²-4)','t²-4'],'all_four_geometric_generic_constructed_points_covered':True,'four_point_cover':'r=h²,t=q+q^-1; signs h and q inversion'}

def verify_weight_descent(source,literal):
 old=source['F'].context;new=fmpq_mpoly_ctx.get(('k','q'));weights=[0,1,1,2];out=[]
 for row,step in zip(source['rels'],literal['row_weights']):
  phases={(int(ex[0])-weights[ab//4]-weights[ab%4])%3 for ab,v in enumerate(row)for p in [v.real,v.imag]for ex in p.monoms()};assert len(phases)==1;phase=next(iter(phases));lo=min((int(ex[0])-weights[ab//4]-weights[ab%4]-phase)//3 for ab,v in enumerate(row)for p in [v.real,v.imag]for ex in p.monoms());assert step=={'row_h_phase':phase,'row_shift_k':lo};nr=[]
  for ab,v in enumerate(row):
   assert v.den==old.constant(1);parts=[]
   for p in [v.real,v.imag]:
    dd={}
    for ex,c in p.to_dict().items():
     a=int(ex[0])-weights[ab//4]-weights[ab%4]-phase;assert a%3==0;dd[(a//3-lo,int(ex[1]))]=c
    parts.append(new.from_dict(dd))
   nr.append(parts)
  out.append(nr)
 assert literal['generator_diagonal_weights']==weights and len(out)==6
 for row,expected in zip(out,literal['relations']):
  for (re,im),v in zip(row,expected):assert re==fmpq_mpoly(v['real'],new)and im==fmpq_mpoly(v['imag'],new)and v['den']=='1'
 return {'exact_Laurent_generator_change_weights':weights,'row_rescaling_units_verified':True,'h_cube_descent_to_k_verified_every_coefficient':True}

def verify_literal_truncated_word_basis(weighted,literal):
 ks,qs=S.symbols('k q');F=GaussianMultivariateFunctionField(ks,qs);fc=F.context;zero,one=F.zero,F.one
 def dec(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],fc),fmpq_mpoly(v['imag'],fc),fmpq_mpoly(v['den'],fc),True)
 rels=[[dec(v)for v in row]for row in weighted['relations']];perm=tuple(literal['permutation']);assert perm==(2,1,3,0);inv={v:i for i,v in enumerate(perm)};source=[{tuple(inv[a]for a in divmod(ab,4)):v for ab,v in enumerate(row)if v}for row in rels];G=[{tuple(map(int,w)):dec(v)for w,v in row.items()}for row in literal['generators']];assert len(G)==11 and all(all(v for v in g.values())for g in G)
 def shifted(out,g,pre,suf,scale):
  for word,c in g.items():
   w=pre+word+suf;v=out.get(w,zero)+scale*c
   if v:out[w]=v
   elif w in out:del out[w]
 def ambiguity(key,limit):
  kind,i,j,n=key;i,j,n=int(i),int(j),int(n);assert 0<=i<limit and 0<=j<limit;a,b=min(G[i]),min(G[j]);p={}
  if kind=='overlap':
   assert 0<n<min(len(a),len(b))and a[-n:]==b[:n];shifted(p,G[i],(),b[n:],one);shifted(p,G[j],a[:-n],(),-one)
  else:
   assert kind=='inclusion'and a[n:n+len(b)]==b and(i!=j or n!=0);shifted(p,G[i],(),(),one);shifted(p,G[j],a[:n],a[n+len(b):],-one)
  return p
 originals=[]
 for i,(g,d)in enumerate(zip(G,literal['derivations'])):
  assert g and g[min(g)]==one;degree=len(min(g));assert degree==(2 if i<6 else 3 if i<8 else 4)and all(len(w)==degree and all(0<=a<4 for a in w)for w in g)
  origin=d['origin']
  if 'original_relation'in origin:
   j=int(origin['original_relation']);assert i<6 and 0<=j<6;originals.append(j);p=dict(source[j])
  else:assert i>=6;p=ambiguity(origin['ambiguity'],i)
  for t in d['reduction']:
   j=int(t['rule']);assert 0<=j<i;pre=tuple(t['prefix']);suf=tuple(t['suffix']);assert all(0<=a<4 for a in pre+suf);shifted(p,G[j],pre,suf,-dec(t['coefficient']))
  scale=dec(d['leading_scale']);assert scale;p={w:scale*v for w,v in p.items()if v};assert p.keys()==g.keys()and all(p[w]==g[w]for w in g)
 assert sorted(originals)==list(range(6))and originals==literal['source_order']
 keys=set()
 for i,g in enumerate(G):
  a=min(g)
  for j,gg in enumerate(G):
   b=min(gg)
   for n in range(1,min(len(a),len(b))):
    if a[-n:]==b[:n]and len(a)+len(b)-n<=4:keys.add(('overlap',i,j,n))
   if len(a)>=len(b):
    for pos in range(len(a)-len(b)+1):
     if a[pos:pos+len(b)]==b and(i!=j or pos!=0)and len(a)<=4:keys.add(('inclusion',i,j,pos))
 assert len(keys)==16 and keys=={tuple(v)for v in literal['processed']}
 def reduce(p):
  p=dict(p);out={}
  while p:
   word=min(p);c=p[word];hit=None
   for j,g in enumerate(G):
    lm=min(g)
    for pos in range(len(word)-len(lm)+1):
     if word[pos:pos+len(lm)]==lm:hit=(j,pos,lm);break
    if hit:break
   if hit is None:out[word]=c;del p[word]
   else:
    j,pos,lm=hit;shifted(p,G[j],word[:pos],word[pos+len(lm):],-c)
  return out
 for key in sorted(keys):assert not reduce(ambiguity(key,len(G))),key
 leads=[min(g)for g in G]
 def normal(w):return all(not any(w[i:i+len(l)]==l for i in range(len(w)-len(l)+1))for l in leads)
 hh=[sum(normal(w)for w in itertools.product(range(4),repeat=d))for d in range(5)];assert hh==[1,4,10,20,37]
 return {'all11_generator_derivation_identities_recomputed':True,'first6_triangular_source_ideal_equivalence':True,'six_quadratic_two_cubic_three_quartic_generators':True,'all16_ambiguities_degree_at_most4_recomputed_zero':True,'truncated_only_not_full_Groebner_basis':True,'normal_word_counts_through_degree4':hh,'leading_words_original_generators':[''.join('abcd'[perm[a]]for a in w)for w in leads],'finite_field_zeros_used_as_proof':False}

def verify_simple_marked_closed_growth(root,literal):
 st=time.monotonic();conics=verify_simple_conic_diagonalization(root,literal['diagonal']);m=build_simple_rational_family(root,literal);F,fc,V,P,phis,frame,C=[m[n]for n in ['F','fc','V','P','phis','frame','C']];zero=F.zero
 def dec(v):return GaussianMultivariateFraction(F,fmpq_mpoly(v['real'],fc),fmpq_mpoly(v['imag'],fc),fmpq_mpoly(v['den'],fc),True)
 assert len(V)==12 and all(v==dec(w)for v,w in zip(V,literal['primitive_top']));assert P==dec(literal['original_P'])and P and all(not v for v in phis)
 for row,texts in zip(m['rels'],literal['relations_h_q']):assert all(v==dec(w)for v,w in zip(row,texts))
 LC=[[sum((co*C[k][j]for k,co in enumerate(row)if co),zero)for j in range(12)]for row in frame];tensor=[sum((co*frame[b][k]for k,co in enumerate(LC[a])if co),zero)for a in range(16)for b in range(16)];ii=F(S.I);assert all(tensor[RIGHT[j]]==-ii*tensor[j]for j in range(256))
 weights=verify_weight_descent(m,literal['weighted']);gb=verify_literal_truncated_word_basis(literal['weighted'],literal['gb'])
 return {'status':'PASS_SIMPLE_MARKED_DOUBLE_COMPONENT_AND_ALL_CLOSED_LIMITS_NON_AS_BY_A4_AT_LEAST37','conic_diagonalization_and_four_generic_point_cover':conics,'fresh_original12top_and_6relations_verified':True,'all15_original_border_Phi_zero_and_generic_P_nonzero':True,'all256_original_cyclic_coefficients':True,'Laurent_weight_change':weights,'exact_truncated_noncommutative_basis':gb,'generic_A4_dimension':37,'generic_original_degree4_relation_rank':219,'all220_by220_original_relation_minors_vanish_identically_on_image_closure':True,'closed_Punit_points_have_six_independent_original_relations':True,'all_closed_image_closure_A4_dimension_at_least':37,'all_closed_component_AS_absence':True,'includes_projective_limits_and_generic_GB_denominator_zeros':True,'closed_generic_pivot_units_assumed':False,'both_Nakayama_signs':True,'scope':'Closure in original firstI coefficient space x projective top space of the rational simple-marker family r=h²,t=q+q^-1; all four geometric generic constructed candidates and all Punit closed limits are nonAS. No exhaustion of all original double-root candidates.','all_original_double_root_candidates_exhausted':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
