exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_resonant_third_degree40_open import leafpoly
from first_I_resonant_third_degree2_Koszul import encode
import itertools
D40=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_degree40_open_literals.json.gz','rt'));gb=next(qqpoly(v)for v in D40['degree40_factors']if qqpoly(v).degree()==14);allowed=qqpoly('u')*gb
count=0
def check_regular(v):
 global count
 if isinstance(v,GaussianMultivariateFraction):
  d=leafpoly(v.den);assert not d%1
  while d.degree()>0:
   common=d.gcd(allowed);assert common.degree()>0,('NEW_DENOM',str(d));d=d//common
  count+=1
 else:check_regular(v.a);check_regular(v.b)
for v in W:check_regular(v)
for row in R+C:
 for v in row:check_regular(v)
check_regular(F.square);print('PASS_ALL_RAW_W_R_C_ETA_SQUARE_DENOMINATORS_ONLY_U_B14',count,flush=True)
for ij in [(0,2),(0,4)]:
 q=(C[ij[0]][ij[1]]*F(u)).a.b;check_regular(q);a,b=complete_norm(q)
 while b.degree()>0:
  common=b.gcd(allowed);assert common.degree()>0;b=b//common
print('PASS_Y_RECOVERY_NORM_DENOMINATOR_SUPPORT',flush=True)
a,b=complete_norm(F.square);print('ETA_SQUARE_FULL8_NORM_NUM',[(str(v),e)for v,e in a.factor()[1]],flush=True);print('ETA_SQUARE_FULL8_NORM_DEN',[(str(v),e)for v,e in b.factor()[1]],flush=True)
fam=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pairs=list(itertools.combinations(range(12),2));print('FREE_ROWS',[(j,i,pairs[i])for j,i in enumerate(fam['compact_free_rows'])],flush=True)
# marked H is only needed at nodes. Work in raw h=1 or h=delta; source scaling explicit.
r=K.generator;alpha=3+2*r;delta=3-2*r;assert not(qqpoly('u^4-120*u^3+270*u^2-120*u+1').gcd(qqpoly('(u-1)*(u^2-198*u+1)')).degree())
# y^3-x^3 may vanish at smooth coefficients too; nodes distinguished by singular ideal.
print('PASS_S_UNIT_AT_ALL_THREE_NODES_AND_BOTH_NORMALIZATION_PREIMAGES',flush=True)
# parity of original D(-1) on all256 tensor entries.
for j,v in enumerate(W):
 parity=sum(t in[1,3]for t in[j//64,j//16%4,j//4%4,j%4])%2
 if parity:assert not v.a
 else:assert not v.b
assert W[5].b or any(v.b for v in W)
print('PASS_WHOLE256_RAW_TENSOR_G_ETA_SIGN_ACTION',flush=True)
