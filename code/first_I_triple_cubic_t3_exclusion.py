"""Exact full-candidate exclusion at (x,y,t)=(3,3,3).

A fresh all-closed cyclic kernel, six original degree-four memberships on
ALL 1365 monomials, and a degree-three identity after six linear equations
prove P² belongs to the original necessary ideal. No modular zero proves
an identity, and no marked, S-unit or V11-unit chart is assumed.
"""
from pathlib import Path
import json,time,itertools,functools,math
import sympy as S
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y

def fresh_triple_curve_cyclic_kernel(root):
 d=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());a,b,c,dd=Y;t=S.Symbol('t',real=True);x,y=S.symbols('x y');m=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*b+c*c+3*a*a+3*a*c+t*b*c],(t,),());assert m['uniform_constraint_rank']==54 and m['kernel'].cols==12
 N=S.Matrix([[S.sympify(v.replace('^','**')).subs({x:3,y:3,S.Symbol('t'):t})for v in row]for row in d['global_kernel_numerator']]);assert (m['kernel']*N[m['free_rows'],:]-N).applyfunc(S.expand)==S.zeros(66,12);assert N[d['compact_free_rows'],:]==S.eye(12)
 return {'all_t_full_kernel_dimension':12,'constant_unit_pivots':54,'global_N_is_full_kernel_at_every_t':True,'free_rows':m['free_rows'],'pivot_columns':m['unit_pivot_columns']}

def fresh_triple_t3_sources(root):
 root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qd=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12)));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));V=ctx.gens();z=ctx.constant(0);o=ctx.constant(1);images=list(V)+[ctx.constant(3)]*3
 def poly(s):return fmpq_mpoly(s,old).compose(*images)
 N=[[poly(c)for c in row]for row in family['global_kernel_numerator']];C=[[z]*12 for _ in range(12)]
 for row,(i,j)in enumerate(itertools.combinations(range(12),2)):C[i][j]=sum((N[row][k]*V[k]for k in range(12)),z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return o
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 Q=[poly(s)for s in qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]];P=pf(tuple(range(6)));sources=[q*V[i]*V[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];assert len(sources)==1665
 return locals()

def verify_triple_cubic_t3_exclusion(root,literal):
 st=time.monotonic();kernel=fresh_triple_curve_cyclic_kernel(root);m=fresh_triple_t3_sources(root);ctx,V,z,Q,P,sources=[m[n]for n in ['ctx','V','z','Q','P','sources']];cols=list(map(int,literal['selected_source_columns']));assert len(cols)==len(set(cols))==1122 and all(0<=j<1665 for j in cols)
 forms=[[fmpq(c)for c in row]for row in literal['linear_annihilators']];assert len(forms)==6 and all(len(row)==12 for row in forms);assert all(forms[i][j]==int(i==j)for i in range(6)for j in range(6));L=[sum((co*V[j]for j,co in enumerate(row)),z)for row in forms]
 mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;where={ex:i for i,ex in enumerate(mons)};A=fmpq_mat(1365,1122);B=fmpq_mat(1365,6)
 for j,k in enumerate(cols):
  for ex,co in sources[k].to_dict().items():A[where[ex],j]=co
 for j,ell in enumerate(L):
  for ex,co in (P*ell).to_dict().items():B[where[ex],j]=co
 coeff=fmpq_mat([[fmpq(c)for c in row]for row in literal['coefficient_matrix']]);assert coeff.nrows()==1122 and coeff.ncols()==6 and A*coeff==B
 # RREF leading coordinates give a global linear parametrization of L=0.
 projected=[-sum((forms[i][j+6]*V[j+6]for j in range(6)),z)for i in range(6)]+list(V[6:]);Qp=[q.compose(*projected)for q in Q];Pp=P.compose(*projected)
 def primitive(q):
  if not q:return q,fmpq(1)
  den=math.lcm(*(int(c.denominator)for c in q.coeffs()));qq=q*den;g=math.gcd(*(int(c)for c in qq.coeffs()));scale=fmpq(den,g);return q*scale,scale
 pq=[];scales=[]
 for q in Qp:
  qq,scale=primitive(q);pq.append(qq);scales.append(scale)
 pp,pscale=primitive(Pp);small=[fmpq(row[0])for row in literal['reduced_degree3_coefficients']];assert len(small)==90
 assert sum((small[6*a+j]*V[6+j]*pq[a]for a in range(15)for j in range(6)),z)==pp
 ca=[sum((small[6*a+j]*V[6+j]for j in range(6)),z)*scales[a]/pscale for a in range(15)];assert Pp==sum((ca[a]*Qp[a]for a in range(15)),z)
 def divide_by_linear_equations(q):
  remainders=[];current=q
  for i in range(6):
   sub=list(V);sub[i]=projected[i];new=current.compose(*sub);quo,rem=divmod(current-new,L[i]);assert not rem;remainders.append(quo);current=new
  return current,remainders
 pcheck,hp=divide_by_linear_equations(P);assert pcheck==Pp;hq=[]
 for a,q in enumerate(Q):
  check,hs=divide_by_linear_equations(q);assert check==Qp[a];hq.append(hs)
 H=[hp[i]-sum((ca[a]*hq[a][i]for a in range(15)),z)for i in range(6)];assert P==sum((ca[a]*Q[a]for a in range(15)),z)+sum((L[i]*H[i]for i in range(6)),z)
 assert P*P==sum((P*ca[a]*Q[a]for a in range(15)),z)+sum((H[i]*(P*L[i])for i in range(6)),z)
 return {'status':'PASS_ALL_ORIGINAL_TRIPLE_CUBIC_T3_PUNIT_CANDIDATES_EMPTY_BY_EXACT_P_SQUARED_NILPOTENCE','full_cyclic_kernel':kernel,'point':[3,3,3],'original_degree4_source_columns':1665,'selected_columns_in_memberships':1122,'all_degree4_monomial_rows_checked':1365,'exact_P_times_linear_memberships':6,'reduced_degree3_rows':56,'reduced_degree3_columns':90,'exact_P_squared_in_ideal_of_original_Q15_and_all495_Pf8':True,'no_S_or_V11_or_marked_chart_assumed':True,'all_original_AS_candidates_at_point_excluded':True,'normalizer_orbit_excluded':'x^3=y^3=27,xy=9,t^2=9; six coefficient points','both_Nakayama_signs_excluded':True,'all_t_on_triple_curve_excluded':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
