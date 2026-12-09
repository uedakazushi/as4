"""Actual unexpanded Q-coefficient circuits and a parent-only resultant.

Dense Q/P expansion stopped at100000terms in separate helpers. Here the
original quadratic coefficients are specified by their literal finite
sum-of-products circuits,not claimed expanded. The only nonzero test is
a proper finite reduction of the actual univariate9-minors/Sylvester30.
Ghost coefficients and original source coefficients are checked exactly.
Native100/40000bit/100000terms/1mproducts;120s stages/600s/2GiB.
"""
import itertools,json,math,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_poly,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz');prior=archive('certificates/first_I_diagonal_parent_ratio_polynomial_minimal_basis_and_uniform_closed_ratio_ranks.json.gz');src=old['fresh_actual_regular_tensor_source'];rr=prior['fresh_right_polynomial_kernel'];K=Field(*sp.symbols('n u A C'));z=K.zero;n,u,A,C=map(K,K.parameters);t=u+1/u
 def dec(c,strip=False):
  if strip:
   assert all(m[4]==0 for key in['real','imag','den']for m,v in c[key]);c={key:[[m[:4],v]for m,v in c[key]]for key in['real','imag','den']}
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 B=[[[dec(c)for c in co]for co in row]for row in rr['actual_polynomial_basis_coefficients']];T=[[dec(c,True)for c in row]for row in src['original_phase_from_actual_C_phase']];raw=[[[sum((T[i][j]*B[j][h][a]for j in range(12)if T[i][j]and B[j][h][a]),z)for a in range(3)]for h in range(4)]for i in range(12)]
 qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];terms=[]
 for text in texts:
  row=[]
  for m,c in sorted(fmpq_mpoly(text,qc).to_dict().items()):
   a,b=[j for j,e in enumerate(m[:12])for unused in range(int(e))];co=K(str(c))*n**int(m[12]+m[13])*t**int(m[14]);row.append((a,b,co))
  terms.append(row)
 # The missing monomial is the square of the second,constant ghost column.
 assert all(not raw[j][1][a]for j in range(12)for a in[1,2])
 for row in terms:assert not sum((co*raw[a][1][0]*raw[b][1][0]for a,b,co in row),z)
 G=[dec(c,True)for c in old['fresh_ratio_independent_common_parent_ghost']['actual_C_phase_ghost']];j=next(j for j in range(12)if G[j]);scale=B[j][1][0]/G[j];assert scale and all(B[j][1][0]==scale*G[j]for j in range(12))
 mons=[tuple(w.count(j)for j in range(4))for w in itertools.combinations_with_replacement(range(4),2)];ghost=mons.index((0,2,0,0));cols=[j for j in range(10)if j!=ghost];degrees=[sum(a*b for a,b in zip(m,[0,0,1,2]))for m in mons];assert sum(degrees[j]for j in cols)==15
 p=1009;vals=[2,3,2,7]
 def ev(c):
  def pol(a):return sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*math.prod(pow(v,int(e),p)for v,e in zip(vals,m))for m,v in a.to_dict().items())%p
  d=pol(c.den);assert d;return(pol(c.real)+469*pol(c.imag))*pow(d,-1,p)%p
 bp=[[nmod_poly([ev(c)for c in co],p)for co in row]for row in raw];zz=nmod_poly([],p);one=nmod_poly([1],p);Q=[]
 for row in terms:
  line=[]
  for m in mons:
   r,s=[j for j,e in enumerate(m)for unused in range(e)];q=zz
   for a,b,co in row:q=q+ev(co)*(bp[a][r]*bp[b][s]+(bp[a][s]*bp[b][r]if r!=s else zz))
   assert q.degree()<=degrees[mons.index(m)];line.append(q)
  assert not line[ghost];Q.append([line[j]for j in cols])
 def det(rows):
  a=[Q[i][:]for i in rows];prev=one;sgn=1
  for j in range(8):
   h=next((i for i in range(j,9)if a[i][j]),None)
   if h is None:return zz
   if h!=j:a[h],a[j]=a[j],a[h];sgn=-sgn
   pv=a[j][j]
   for i in range(j+1,9):
    for h in range(j+1,9):v=a[i][h]*pv-a[i][j]*a[j][h];quo,rem=divmod(v,prev);assert not rem;a[i][h]=quo
   for i in range(j+1,9):a[i][j]=zz
   prev=pv
  return sgn*a[8][8]
 rows0=list(range(9));rows1=[0,2,4,6,8,10,12,13,14];d0,d1=det(rows0),det(rows1);assert d0.degree()==d1.degree()==15;g,b0,b1=d0.xgcd(d1);assert g==one and b0*d0+b1*d1==one
 S=[[0]*30 for _ in range(30)]
 for j in range(15):
  for a in range(16):S[a+j][j]=int(d0[a]);S[a+j][15+j]=int(d1[a])
 res=int(nmod_mat(S,p).det());assert res
 assert all(not c.imag for row in raw for co in row for c in co);assert all(not co.imag for row in terms for a,b,co in row)
 out={'status':'EXACT_ORIGINAL_QUADRATIC_COEFFICIENT_CIRCUITS_WITH_NONZERO_PARENT_ONLY_SYLVESTER_RESULTANT',
 'parameters':['n','u','A','C'],'ratio_variable':'k','actual_original_phase_ratio_coefficients':[[[encode(c)for c in co]for co in row]for row in raw],
 'actual_original_quadratic_circuit_terms':[[[a,b,encode(co)]for a,b,co in row]for row in terms],
 'actual_coefficient_matrix_N_definition':'Let R[a,h](k)=sum_power actual_original_phase_ratio_coefficients[a][h][power]*k^power. For each recorded original quadratic term(a,b,c),the coefficient of psi_r*psi_s is c*(R[a,r]*R[b,s]+R[a,s]*R[b,r]) if r<s,and c*R[a,r]*R[b,r] if r=s. Sum over exactly the listed terms. The ghost-square coefficient is exactly zero. N consists of the other nine columns in the recorded order. These are literal exact arithmetic circuits;global dense coefficient expansion is not asserted.',
 'quadratic_monomials':[list(mons[j])for j in cols],'column_ratio_degree_upper_bounds':[degrees[j]for j in cols],
 'all15_original_ghost_square_coefficients_exact_zero':True,'actual_ghost_column_scalar_relative_to148':encode(scale),'all12_original_ghost_column_identities_exact':True,
 'indexed_two_actual9minor_rows':[rows0,rows1],'actual_minor_ratio_degree_upper_bound':15,
 'actual_Sylvester30_definition':'d_j(k)=det(N[recorded_rows_j,all9columns]),kept as an actual indexed determinant. Coefficient map (U,V)->U*d0+V*d1 for degU,degV<15,with coefficient basis1,k,...,k29. Its actual30determinant R(n,u,A,C) is kept unexpanded;it is independent of k.',
 'proper_common_finite_nonzero_resultant_witness':{'p':p,'parameters':vals,'all_actual_circuit_input_denominators_nonzero':True,'actual_minor_coefficients':[[int(d[a])for a in range(16)]for d in[d0,d1]],'Bezout_coefficients':[[int(b[a])for a in range(15)]for b in[b0,b1]],'all30_finite_Bezout_coefficients_exact':True,'actual_Sylvester30_determinant':res,'actual_minor_degrees':[15,15]},
 'open_definition':'Omega of149,all actual raw-phase and original quadratic circuit coefficient denominators,and the actual parent-only Sylvester determinant R nonzero. All denominators and R are independent of k. This open is nonempty by the same proper seed used in149 and the recorded nonzero resultant reduction.',
 'all_ratio_positive_identity':'The universal adjugate identity for the actual Sylvester30 gives U(k)*d0(k)+V(k)*d1(k)=R with degU,degV<15. For each of the nine monomials m,the ordinary actual9matrix adjugate gives d_j*m as an originalQ-linear combination. Combining gives R*m in the original15Q ideal. No expanded determinants,cofactors or global Q coefficient polynomials are claimed.',
 'closed_consequence':'On this parent-only open,the original15Q ideal in the four polynomial phases equals the ideal generated by all quadratic monomials except psi1^2. Its projective scheme is the reduced ghost point[0:1:0:0] at EVERY closed k. At k!=+-1 this four-phase source is the full original parent source,so the originalPunit targetAS locus is empty. At k+-1 additional source directions must be retained;the opposite ratio-i has already been excluded globally in147. Thus any originalPunit AS with parent coefficients in this open must have kappa=+i.',
 'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st}
 signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_parent_uniform_ratio_resultant.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,'resultant_mod1009',res,flush=True);return out


if __name__=='__main__':run()
