from pathlib import Path
from importlib.machinery import SourceFileLoader
import json,time,math
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpq
start=time.monotonic();s=json.load(open('work/6105_saturated_five_linear_frame.json'));assert s['all81_native_polynomial_inverse_identities'];pc=fmpz_mpoly_ctx.get(('k',));arith=SourceFileLoader('as4_global_frame_RF','code/exact_parameter_fraction.py').load_module();arith.PC=pc;arith.PZERO=pc.constant(0);arith.PONE=pc.constant(1);RF=arith.RF;ZERO=RF();R=s['R_matrix_coefficients'];T=s['inverse_T_matrix_coefficients'];order=sorted(range(5),key=lambda j:s['row_frame_degrees'][j]);B=[];scales=[]
for i in order:
 row=[[fmpq(c)for c in cs]for cs in R[i]];D=math.lcm(*(int(c.denominator)for cs in row for c in cs));G=math.gcd(*(abs(int(c*D))for cs in row for c in cs));B.append([pc.from_dict({(e,):int(c*D)//G for e,c in enumerate(cs)if c})for cs in row]);scales.append(str(fmpq(D,G)))
polys=[]
for j in range(9):
 o=json.load(open('work/6083_Pw_normal_forms/'+str(j)+'.json'));assert o['status']=='PASS_NATIVE_PW_REDUCED_BY_KNOWN_ORIGINAL_Q_PF_IDEAL_GENERATORS';polys.append({tuple(m):RF(fmpz_mpoly(c[0],pc),fmpz_mpoly(c[1],pc),False)for m,c in o['polynomial']})
mons=sorted(set().union(*(p.keys()for p in polys)))
for i,row in enumerate(B):
 for m in mons:assert not sum((RF(c)*p.get(m,ZERO)for c,p in zip(row,polys)),ZERO),('GLOBAL_FIVE_FRAME_NOT_ORIGINAL_NF_SYZYGY',i,m)
Kcols=[[[fmpq(c)for c in T[i][j]]for j in range(5,9)]for i in range(9)];D=math.lcm(*(int(c.denominator)for row in Kcols for cs in row for c in cs));kernel=[[pc.from_dict({(e,):int(c*D)for e,c in enumerate(cs)if c})for cs in row]for row in Kcols]
for row in B:
 for j in range(4):assert not sum((c*kernel[i][j]for i,c in enumerate(row)),pc.constant(0))
report={'status':'PASS_NATIVE_GLOBAL_RANK5_POLYNOMIAL_FRAME_GENERIC_P_LINEAR_MEMBERSHIPS_ONLY','primitive_five_linear_rows':[[str(p)for p in row]for row in B],'row_degrees':[max(int(p.degrees()[0])for p in row if p)for row in B],'row_indices_in_unimodular_completion':order,'row_rational_unit_scales':scales,'global_four_kernel_matrix':[[str(p)for p in row]for row in kernel],'kernel_rational_unit_clearer':str(D),'all_five_times_four_kernel_products_zero':True,'all_five_NF_syzygies_26_coefficients_verified':True,'global_rank5_for_all_closed_k_from_polynomial_inverse_completion':True,'closed_original_P_linear_necessity_proved':False,'scope':'Globalpolynomialframe/fullrank atALLclosedk; nativeNF5relationsproveoriginalP*BmembershipONLYoverQQ(k). Neednewintegercertificates/unitcoversbeforeclosednecessity. Fourspacekernelhasno κ-dependentdenominators.','seconds':time.monotonic()-start};Path('work/6106_global_five_frame_field_membership.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'degrees',report['row_degrees'],'seconds',report['seconds'],flush=True)
