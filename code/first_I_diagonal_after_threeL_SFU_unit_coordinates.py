"""Actual SFU+ell/m coordinates, allclosed unitdet and lowerdegree source.
QQ(r,s)[y]/y2-s,Gaussian scalars;100degree/40000bit/1mproducts/
100kterms,120sstage/600swhole/2GiB. No recognition implication assumed.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));J=archive('certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz')['fresh_actual_J_original_top_intertwining'];g=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz');old=g['fresh_actual_constant_determinant48_adapted_coordinates'];fixed=archive('research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz')['record'];K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;P0=(z,z);P1=(o,z);t=2*(1+s)/(1-s)
 def dec(c):
  pp=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pp(c['real']),pp(c['imag']),pp(c['den'])))
 def add(a,b):return(a[0]+b[0],a[1]+b[1])
 def neg(a):return(-a[0],-a[1])
 def scale(a,c):return(a[0]*c,a[1]*c)
 def mul(a,b):return(a[0]*b[0]+s*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
 def inv(a):n=a[0]*a[0]-s*a[1]*a[1];assert n;return(a[0]/n,-a[1]/n)
 TT=[[tuple(map(dec,pair))for pair in row]for row in J['actual_original_top_adapted_five_even_odd']];M=[TT[4],TT[5],[add(scale(a,t),neg(b))for a,b in zip(TT[5],TT[6])],[P0,P0,P0,P1,P0],[P0,P0,P0,P0,P1]];A=[row[:3]for row in M[:3]];forms=[[tuple(map(dec,pair))for pair in row]for row in fixed['actual_original_identity_S_F_U_forms']];assert A==forms
 def det2(a,b,c,d):return add(mul(a,d),neg(mul(b,c)))
 det=P0
 for perm in itertools.permutations(range(3)):
  sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));v=P1
  for i,j in enumerate(perm):v=mul(v,A[i][j])
  det=add(det,scale(v,K(sign)))
 detinv=inv(det);Ai=[[P0]*3 for _ in range(3)]
 for i,j in itertools.product(range(3),repeat=2):
  rr=[k for k in range(3)if k!=j];cc=[k for k in range(3)if k!=i];Ai[i][j]=mul(scale(det2(A[rr[0]][cc[0]],A[rr[0]][cc[1]],A[rr[1]][cc[0]],A[rr[1]][cc[1]]),K((-1)**(i+j))),detinv)
 Mi=[[P0]*5 for _ in range(5)]
 for i,j in itertools.product(range(3),range(3)):Mi[i][j]=Ai[i][j]
 for i,j in itertools.product(range(3),[3,4]):
  v=P0
  for k in range(3):v=add(v,mul(Ai[i][k],M[k][j]))
  Mi[i][j]=neg(v)
 Mi[3][3]=Mi[4][4]=P1
 for X,Y in[(M,Mi),(Mi,M)]:
  for i,j in itertools.product(range(5),repeat=2):
   v=P0
   for k in range(5):v=add(v,mul(X[i][k],Y[k][j]))
   assert v==(P1 if i==j else P0)
 norm=det[0]*det[0]-s*det[1]*det[1];assert norm and not norm.imag;fac=lambda p:[(str(f/f.leading_coefficient()),int(e))for f,e in p.factor()[1]];nf,df=fac(norm.real),fac(norm.den);units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'};assert{f for f,e in nf+df}<=units,('SFU_determinant_extra_closed_poles',nf,df)
 normmodel=s**4*(s+1)**2*(r*r*s-1)**14*(s-1)**26;normscalar=norm/normmodel;assert normscalar and not normscalar.imag and all(not any(m)for m in normscalar.real.to_dict())and all(not any(m)for m in normscalar.den.to_dict());assert normscalar*normmodel==norm
 print('PASS_ALL_CLOSED_SFU_COORDINATE_UNIT_DET','norm_factors',nf,df,'products',K.multiplications,'seconds',time.monotonic()-st,flush=True);source=[[[dec(c)for c in row]for row in rr]for rr in old['actual_adapted_unit_normalized_polynomial_C']];new=[]
 for a,b in itertools.product(range(12),repeat=2):
  row=[]
  for j in range(5):
   v=P0
   for k in range(5):
    if source[a][b][k]and any(Mi[k][j]):v=add(v,scale(Mi[k][j],source[a][b][k]))
   row.append(v)
  new.append(row)
 profiles=[];clearings=[];polynomial=[];polynomial_objects=[];column_scales=[]
 for j in range(5):
  signal.alarm(120);D=K.context.constant(1)
  for row in new:
   for c in row[j]:assert not c.imag;D*=c.den//D.gcd(c.den)
  factors=fac(D);assert{f for f,e in factors}<=units;DD=K(GaussianMultivariateFraction(K.native,D,K.native.polynomial_zero,K.native.polynomial_one));pairs=[scale(row[j],DD)for row in new];G=None
  for pair in pairs:
   for c in pair:
    assert c.den==K.native.polynomial_one and not c.imag
    if c:G=c.real if G is None else G.gcd(c.real)
  assert G is not None;assert{f for f,e in fac(G)}<=units,('source_extra_content_not_removed',fac(G));GG=K(GaussianMultivariateFraction(K.native,G,K.native.polynomial_zero,K.native.polynomial_one));pairs=[scale(pair,o/GG)for pair in pairs];profiles.append([max((int(c.real.degrees()[k])for pair in pairs for c in pair if c),default=-1)for k in range(2)]);polynomial.append([[encode(c)for c in pair]for pair in pairs]);polynomial_objects.append(pairs);column_scales.append(DD/GG);clearings.append({'denominator_working_unit':encode(DD),'removed_workingunit_polynomial_content':encode(GG),'actual_factors':factors,'content_factors':fac(G)})
 for ab in range(144):
  signal.alarm(120);aa,bb=divmod(ab,12)
  for k in range(5):
   value=P0
   for j in range(5):value=add(value,mul(polynomial_objects[j][ab],scale(M[j][k],o/column_scales[j])))
   assert value==(source[aa][bb][k],z),('all_original_C_inverse_coefficients',aa,bb,k)
 out={'status':'EXACT_ALL_CLOSED_SFU_ELL_M_UNIT_COORDINATES_AND_ORIGINAL_C_SOURCE','new_coordinate_labels':['original_top4_S','original_top5_F','t_original_top5_minus_top6_U','ell','m'],'actual_five_coordinate_matrix':[[[encode(c)for c in pair]for pair in row]for row in M],'actual_five_inverse':[[[encode(c)for c in pair]for pair in row]for row in Mi],'all50_inverse_entries_both_y_components_exact':True,'actual_three_coordinate_determinant':list(map(encode,det)),'actual_determinant_y_norm':encode(norm),'actual_determinant_norm_scalar_unit':encode(normscalar),'actual_norm_factorization_polynomial_identity_verified':True,'actual_unit_norm_numerator_factors':nf,'actual_unit_norm_denominator_factors':df,'actual_polynomial_C_source_columns_both_y_components':polynomial,'actual_source_column_unit_clearing_ledger':clearings,'actual_source_r_s_degree_profile':profiles,'all1440_original_C_inverse_real_y_coefficients_exact':True,'new_J_coordinates_caution':'Old30realQarefirstsubstitutedwiththeFULLydependentphaseinverse;doNOTassumebothycomponentsseparatelynecessaryinnewSFUcoordinates. UseactualcoveryparameteroractualtransformedJaction.','source_scope':'Exactallclosedinvertiblephasechangefrom163;originalASrecognitionstillrequiresell/mzero. Newfirst3coordinatesareactualSFU,nofieldrankminor/n1exclusion.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_SFU_unit_coordinates.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_SFU_ALL_CLOSED_UNIT_COORDINATES_AND_SOURCE','profiles',profiles,'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
