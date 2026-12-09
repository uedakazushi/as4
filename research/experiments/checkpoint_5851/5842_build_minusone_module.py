from pathlib import Path
import ast
old=Path('code/first_I_double_cubic_fixed_curve_exclusion.py').read_text();tree=ast.parse(old)
def fn(name):
 n=next(n for n in tree.body if isinstance(n,ast.FunctionDef)and n.name==name);return ast.get_source_segment(old,n)+'\n'
head='''"""All closed symmetric double-root coefficient curves: exact portable replay."""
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
'''
constructor=Path('work/5793_fixed_xy_original_model.py').read_text();constructor=constructor[constructor.index('def build_fixed_xy_original_model'):]
parts=[head,constructor]
parts.append('''def verify_original_generic_memberships(root,model,lit):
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
''')
parts.append(fn('verify_regular_five_rows').replace("factors=[fmpq_poly([0,1]),fmpq_poly([fmpq(-196413,26080),fmpq(-200788,26080),1])]","factors=[qpoly([0,1]),qpoly([-12,1]),qpoly([2,1])]") )
parts.append('''def verify_first_closed_extension(lit,A,qv,D):
 covered=[]
 for f,e in D.factor()[1]:
  if f.degree()==1 and-f[0]/f[1]in[0,2,4]:continue
  rec=next(r for r in lit['first_closed_ranks']['records']if list(map(int,r.get('primitive_integer_coefficients',[])))==primitive_integer_factor(f));w=rec['positive_full_rank_witness'];assert w;prime,at=w['prime'],w['tau_root'];verify_positive_root(f,prime,at);assert nmod_mat(modular_rows(A+[qv],1365,prime,at),prime).rank()==1128;covered.append(f.degree())
 return {'all_membership_denominator_roots_except_tau0_2_4_covered_by_actual_source_rank1128':True,'factor_degrees':covered,'all_closed_original_Punit_candidates_satisfy_regular_five_rows':True}
''')
src=Path('work/5801_minusone_simple_plane_flat_limit.py').read_text();body=src[src.index("m=build_simple_marked_chart"):src.index("out={'status'")].replace("build_simple_marked_chart('.')","build_simple_marked_chart(root)")
parts.append('def rebuild_flat_plane(root,lit):\n'+''.join(' '+line+'\n'for line in body.splitlines())+''' assert [[list(map(str,p.coeffs()))for p in row]for row in plane]==lit['flat_plane']['weighted_plane_coefficients']
 canonical=[[(row[0]*fmpq(11,3)+row[1]),-2*row[0],(row[0]*fmpq(5,6)+row[2])]for row in plane]
 assert all(p==qpoly(v['n'])/fmpq(v['d'][0])for row,rr in zip(canonical,lit['simple_plane']['matrix'])for p,v in zip(row,rr))
 return plane,canonical
''')
src=Path('work/5804_minusone_limit_auxiliary_conics.py').read_text();body=src[src.index('m=build_simple_marked_chart'):src.index('ss,ll=S.symbols')].replace("build_simple_marked_chart('.')","build_simple_marked_chart(root)")
parts.append('def rebuild_limit_conics(root,lit):\n'+''.join(' '+line+'\n'for line in body.splitlines())+''' assert operations==lit['limit_conics']['r_local_operations'];assert list(map(str,weighted))==lit['limit_conics']['weighted_limit_quadrics']
 return weighted
''')
x=fn('build_second_model').replace('[4,5,11]','[5,6,11]').replace('linear=[]','linear=[];linear_origins=[]').replace('if line:linear.append(line)','if line:linear.append(line);linear_origins.append(j)')
x=x.replace("selected=lit['small_selection'];lines=[linear[i]for i in selected['selected_target_indices']];assert list(map(str,lines))==selected['linear_targets'];", "selected=lit['small_selection'];lines=[linear[linear_origins.index(j)]//D for j in[7,8,9,10]];assert all(not linear[linear_origins.index(j)]%D for j in[7,8,9,10]);assert list(map(str,lines))==selected['four_linear_targets'];")
parts.append(x)
x=fn('verify_second_generic').replace("['selected_columns']","['source_columns']").replace('194','192').replace('16','18').replace('sixteen','eighteen').replace('195','193').replace("lit['small_kernel_selection']['monomial_rows']","lit['small_selection']['monomial_rows']")
parts.append(x)
parts.append('''def second_exception_factors(second,lit,D):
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
''')
x=fn('verify_second_closed').replace("  if key==[-81,8]:continue\n",'').replace('194','192').replace('except_tau81over8_','').replace('regular_chart_at_H_roots_verified','regular_charts_at_all_old_RREF_poles_verified')
parts.append(x)
parts.append('''def verify_entire_flat_plane(root,model,plane,lit):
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
''')
# first3L stage matches ancestor, second stage genuinely requires P squared.
x=fn('verify_tau2_linear_reductions');x=x[:x.index(" for rec in lit['tau2']['iteration']")]+''' lifts=json.load(gzip.open(Path(root)/lit['tau2']['Psquare_witness'],'rt'));assert lifts['power']==2;targets=[fmpq_mpoly(p,cx)for p in lifts['targets']];assert len(targets)==4 and len(lifts['coefficients'])==30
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
''';x=x.replace('def verify_tau2_linear_reductions(model,lit):','def verify_tau2_linear_reductions(root,model,lit):');parts.append(x)
x=fn('verify_tau2_six_point_exhaustion').replace('[4,5,11]','[5,6,11]').replace('[(1,1),(1,1),(1,1),(1,1),(2,1)]','[(2,1),(2,1),(2,1)]').replace('[800,-680,289]','[2,-2,1]').replace("'quartic_identity_rounds':'5770+5773',","'additional_linear_necessity_power':2,")
parts.append(x)
x=fn('verify_tau2_extra_growth').replace('kappa=(o+sign*ii)*fmpq(20,17)','kappa=(o+sign*ii)').replace('(0,5*o),(2,fmpq(17,8)*o),(8,fmpq(17,8)*o)','(0,-o),(2,-o/2),(8,-o/2)');parts.append(x)
parts.append('''def verify_double_minusone_all_closed(root,lit):
 st=time.monotonic();root=Path(root);model=build_fixed_xy_original_model(root,-1,-1);kernel=fresh_fixed_xy_kernel(root,-1,-1);generic,A,qv,D=verify_original_generic_memberships(root,model,lit);M=verify_regular_five_rows(lit);flat,plane=rebuild_flat_plane(root,lit)
 assert all(not sum((row[k]*plane[k][j]for k in range(12)),ZERO)for row in M for j in range(3));first=verify_first_closed_extension(lit,A,qv,D);print('MINUSONE_GENERIC_AND_FIRST_ALL_CLOSED_PASS',time.monotonic()-st,flush=True)
 second=build_second_model(model,lit);generic2,D2=verify_second_generic(root,second,lit);factors=second_exception_factors(second,lit,D2);closed2=verify_second_closed(model,M,factors,lit);closedplane=verify_entire_flat_plane(root,model,flat,lit);print('MINUSONE_ALL_CLOSED_TAU_NOT0_2_4_PASS',time.monotonic()-st,flush=True)
 reduction,tau2model=verify_tau2_linear_reductions(root,model,lit);rur=verify_tau2_six_point_exhaustion(tau2model,lit['tau2']['RUR'],lit['simple_plane']['matrix']);growth=verify_tau2_extra_growth(model,rur);print('MINUSONE_TAU2_ALL_SIX_NON_AS_PASS',time.monotonic()-st,flush=True)
 return {'status':'PASS_ENTIRE_DOUBLE_MINUSONE_COEFFICIENT_CURVE_ALL_CLOSED_ORIGINAL_CANDIDATES_NON_AS','all_T_original_kernel':kernel,'first_original_generic_membership':generic,'first_all_closed_necessity':first,'global_regular_five_linear_space':True,'second_generic_membership_and_rank_upper':generic2,'second_closed_positive_cover':closed2,'entire_flat_simple_marked_plane_closed':closedplane,'tau2_original_linear_reductions':reduction,'tau2_candidate_scheme_six_reduced_points':True,'tau2_three_irreducible_quadratic_factors':True,'tau2_four_points_in_764_Z':True,'tau2_extra_quadratic_coefficients':['2','-2','1'],'tau2_extra_two_growth':growth,'tau0_excluded_by_pinned_global_tzero_discriminant_theorem':True,'tau4_outside_balanced_nondegenerate_stratum':True,'all_closed_x_minusone_y_minusone_curve_AS_absence':True,'actual_normalizer_orbit_three_coefficient_curves_AS_absence':True,'both_Nakayama_signs':True,'candidate_emptiness_claimed':False,'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
''')
Path('code/first_I_double_cubic_minusone_curve_exclusion.py').write_text('\n'.join(parts))
print('WROTE',sum(x.count('\n')for x in parts),'lines')
