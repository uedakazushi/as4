from pathlib import Path
import json,itertools,sys,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
root=Path.cwd();sys.path.insert(0,str(root/'code'));from first_I_double_cubic_simple_plane_all_closed import rebuild_simple_plane
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));x=fmpq_poly([0,1]);one=fmpq_poly([1]);zero=fmpq_poly([])
def sp(text):
 dd={}
 for e,c in fmpq_mpoly(text,pc).to_dict().items():dd[int(e[1])]=dd.get(int(e[1]),fmpq(0))+c*2**int(e[0])
 return fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)])
def allowed(q,factors):
 assert q;out=[]
 for f in factors:
  a=0
  while q.degree()>0 and not q%f:q//=f;a+=1
  out.append(a)
 assert q.degree()==0,'UNPROCESSED_CLOSED_PARAMETER_FACTOR';return out
class RF:
 def __init__(self,n=0,d=1):
  if isinstance(n,RF):self.n,self.d=n.n,n.d;return
  n=n if isinstance(n,fmpq_poly)else fmpq_poly([n]);d=d if isinstance(d,fmpq_poly)else fmpq_poly([d]);assert d;g=n.gcd(d);n//=g;d//=g;c=d.leading_coefficient();self.n=n/c;self.d=d/c
 def __add__(a,b):b=RF(b);return RF(a.n*b.d+b.n*a.d,a.d*b.d)
 __radd__=__add__
 def __neg__(a):return RF(-a.n,a.d)
 def __sub__(a,b):return a+-RF(b)
 def __rsub__(a,b):return RF(b)+-a
 def __mul__(a,b):b=RF(b);return RF(a.n*b.n,a.d*b.d)
 __rmul__=__mul__
 def __bool__(a):return bool(a.n)
 def enc(a):return{'numerator_coefficients':list(map(str,a.n.coeffs())),'denominator_coefficients':list(map(str,a.d.coeffs()))}
def matrix(texts,count,prefix):
 ctx=fmpq_mpoly_ctx.get(tuple(prefix+str(i)for i in range(count))+('k','tau'));out=[]
 for text in texts:
  row=[zero for _ in range(count)]
  for e,c in fmpq_mpoly(text,ctx).to_dict().items():assert sum(e[:count])==1;j=next(i for i in range(count)if e[i]);row[j]+=fmpq_poly([0]*int(e[-1])+[c*2**int(e[-2])])
  out.append(row)
 return out
nine=json.load(open('work/5889_double_surface_conditional_model.json'));six=json.load(open('work/5906_conditional_six_free_model.json'));five=json.load(open('work/5936_five_after_quadric_K_model.json'));extra=json.load(open('work/5894_double_surface_conditional_source_report.json'));checks=[]
for label,texts in [('nine',nine['parameter_contents']),('extra18',extra['extra_parameter_contents']),('six',six['removed_parameter_contents']),('five',five['parameter_contents'])]:
 for i,text in enumerate(texts):
  p=fmpq_mpoly(text,pc)
  if not p:checks.append({'model':label,'index':i,'zero_source_no_division':True});continue
  q=sp(text);assert q,'NONZERO_GLOBAL_CONTENT_VANISHES_IDENTICALLY_AT_KAPPA2';powers=allowed(q,[x]);checks.append({'model':label,'index':i,'tau_unit_power':powers[0]})
D9=sp(nine['embedding_common_denominator']);allowed(D9,[x]);D6=sp(six['common_D']);D5=sp(five['D']);assert D6==2 and D5==5
G9=matrix(nine['restricted12top_scaled'],9,'w');G6=matrix(six['images'],6,'v');G5=matrix(five['six_images'],5,'w')
Uidx=[0,1,3,4,5,6,8,9,11]
for i,j in enumerate(Uidx):
 row=[a+2*b for a,b in zip(G9[0],G9[7])]if j==0 else G9[j]
 assert row==[D9 if i==h else zero for h in range(9)]
for i,j in enumerate(six['free_indices']):assert G6[j]==[D6 if i==h else zero for h in range(6)]
for i,j in enumerate(five['six_free']):assert G5[j]==[D5 if i==h else zero for h in range(5)]
A=[[sp(s)for s in f['linear_coefficients']]for f in json.load(open('work/5900_conditional_parameter_module.json'))['targets']]
assert all(not sum((A[i][j]*G6[j][h]for j in range(9)),zero)for i in range(3)for h in range(6))
def det(m):
 if len(m)==1:return m[0][0]
 return sum(((-1)**j*m[0][j]*det([row[:j]+row[j+1:]for row in m[1:]])for j in range(len(m))),zero)
ag=zero
for cols in itertools.combinations(range(9),3):ag=ag.gcd(det([[row[j]for j in cols]for row in A]))
ag/=ag.leading_coefficient();assert ag==(x-fmpq(6,7))**2
M=matrix(json.load(open('work/5907_six_free_marker_tests.json'))['marker_linears'],6,'v');K=[(M[0][j]+M[1][j]/12-M[2][j]/6)*fmpq(3,20)for j in range(6)];assert K[0]==1 and all(not sum((K[j]*G5[j][h]for j in range(6)),zero)for h in range(5))
d1=det([[row[j]for j in [0,1,5]]for row in M]);d2=det([[row[j]for j in [0,2,5]]for row in M]);r0,r1=d1,d2;s0,s1=one,zero;t0,t1=zero,one
while r1:q,r2=divmod(r0,r1);r0,r1=r1,r2;s0,s1=s1,s0-q*s1;t0,t1=t1,t0-q*t1
assert r0.degree()==0;c=r0[0];s0/=c;t0/=c;assert s0*d1+t0*d2==1
literal=rebuild_simple_plane(root);Pi=[];plane_units=[]
for i,row in enumerate(literal):
 out=[]
 for j,z in enumerate(row):n,d=sp(z['n']),sp(z['d']);powers=allowed(d,[x,x-4]);plane_units.append({'row':i,'col':j,'tau_power':powers[0],'tau_minus_four_power':powers[1]});out.append(RF(n,d))
 Pi.append(out)
for i,j in enumerate([4,5,11]):assert all(not(Pi[j][h]-int(i==h))for h in range(3))
Pi9=[[a+2*b for a,b in zip(Pi[0],Pi[7])]]+[Pi[j]for j in [1,3,4,5,6,8,9,11]];Pi6=[Pi9[j]for j in six['free_indices']]
assert all(not(sum((RF(G9[i][j])*Pi9[j][h]for j in range(9)),RF())-RF(D9)*Pi[i][h])for i in range(12)for h in range(3))
assert all(not(sum((RF(G6[i][j])*Pi6[j][h]for j in range(6)),RF())-RF(D6)*Pi9[i][h])for i in range(9)for h in range(3))
assert all(not sum((RF(A[i][j])*Pi9[j][h]for j in range(9)),RF())for i in range(3)for h in range(3))
assert all(not sum((RF(M[i][j])*Pi6[j][h]for j in range(6)),RF())for i in range(3)for h in range(3))
r={'status':'PASS_ALL_CLOSED_KAPPA2_TAU_UNIT_TAU_NOT4_MARKER_KERNEL_EQUALS_ORIGINAL_PARENT768_SIMPLE_PLANE_WITH_BEZOUT_RANK3','all_original_nine_six_five_removed_parameter_contents_only_tau_units':checks,'nine_embedding_D_coefficients':list(map(str,D9.coeffs())),'six_D':'2','five_D':'5','nine_free_coordinate_block_equals_D9_identity':True,'six_and_five_free_blocks_nonzero_constant_identity':True,'additional_A3_all_minor_gcd_coefficients':list(map(str,ag.coeffs())),'A3_six_kernel_full_except_tau6over7':True,'six_generic_family_satisfies_all_three_A_rows_all_tau':True,'K_v0_coefficient_constant_one_and_five_kernel_full_all_tau':True,'marker_rank3_two_minor_column_sets':[[0,1,5],[0,2,5]],'marker_two_minor_coefficients':[list(map(str,d1.coeffs())),list(map(str,d2.coeffs()))],'marker_two_minor_Bezout_coefficients':[list(map(str,s0.coeffs())),list(map(str,t0.coeffs()))],'marker_Bezout_product_sum_exactly_one':True,'parent_plane_Z4_Z5_Z11_identity_block_all_closed_rank3':True,'all12_nine_embedding_of_plane_matches_original_plane':True,'all9_six_embedding_of_plane_matches_original_nine_plane':True,'all3_A_forms_and_all3_markers_zero_on_fresh_original_plane':True,'plane_denominator_units_checked':plane_units,'six_plane_frame':[[z.enc()for z in row]for row in Pi6],'scope':'Closedlinearplaneidentificationonly. ASabsence followsONLYwhen actualoriginalcandidatesin6+K+M0M1necessary verified, includingtau6over7specialsource. Parent768thenappliesallκ2τunitτnot4; knownτ4excludedparent777. Othercharts/fullAS4notclaimed.','seconds':time.monotonic()-st};Path('work/6489_closed_marker_plane_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],'minors',d1,d2,'Bezout',s0,t0,'seconds',r['seconds'],flush=True)
