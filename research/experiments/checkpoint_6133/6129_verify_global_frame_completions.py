from pathlib import Path
import json,time
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));zero=fmpq_poly([]);one=fmpq_poly([1]);first=json.load(open('work/6105_saturated_five_linear_frame.json'));five=json.load(open('work/6106_global_five_frame_field_membership.json'));two=json.load(open('work/6111_global_two_frame.json'))
def coeffs(v):return fmpq_poly([fmpq(c)for c in v])
def parse(t):
 p=fmpq_mpoly(t,pc);d=p.to_dict();return fmpq_poly([d.get((i,),fmpq(0))for i in range(max((e[0]for e in d),default=-1)+1)])
def ratio(a,b):
 assert a and b and a.degree()==b.degree();c=a[a.degree()]/b[b.degree()];assert c and a==b*c;return c
records=[];products=0
for name,source,rows,kernel,n,m,order in [('five',first,five['primitive_five_linear_rows'],five['global_four_kernel_matrix'],9,5,five['row_indices_in_unimodular_completion']),('two',two,two['primitive_two_linear_rows'],two['global_two_kernel_matrix'],4,2,[0,1])]:
 R=[[coeffs(c)for c in row]for row in source['R_matrix_coefficients']];T=[[coeffs(c)for c in row]for row in source['inverse_T_matrix_coefficients']];B=[[parse(c)for c in row]for row in rows];K=[[parse(c)for c in row]for row in kernel];assert sorted(order)==list(range(m))
 for A,C in [(R,T),(T,R)]:
  for i in range(n):
   for j in range(n):assert sum((A[i][h]*C[h][j]for h in range(n)),zero)==(one if i==j else zero);products+=1
 scales=[]
 for i,ri in enumerate(order):
  j=next(j for j in range(n)if R[ri][j]);c=ratio(B[i][j],R[ri][j]);assert all(a==b*c for a,b in zip(B[i],R[ri]));scales.append(str(c))
 i,j=next((i,j)for i in range(n)for j in range(n-m)if T[i][m+j]);unit=ratio(K[i][j],T[i][m+j])
 assert all(K[i][j]==T[i][m+j]*unit for i in range(n)for j in range(n-m))
 for row in B:
  for j in range(n-m):assert not sum((row[i]*K[i][j]for i in range(n)),zero)
 records.append({'frame':name,'matrix_size':n,'number_of_linear_rows':m,'row_constant_unit_scales':scales,'row_order':order,'kernel_constant_unit_scale':str(unit),'all_closed_rank':m,'all_closed_full_kernel_dimension':n-m})
report={'status':'PASS_ALL_CLOSED_POLYNOMIAL_UNIMODULAR_COMPLETIONS_BOTH_SIDES_AND_CONSTANT_UNIT_FRAME_KERNEL_IDENTIFICATIONS','native_inverse_products_checked':products,'frames':records,'scope':'Untrusted frame arrays certified directly by polynomial inverse identities and nonzero constantunits, no Smith/NF/CAS statuses used. Entireker at everyclosedk. Original source necessity separate and notassertedhere.','seconds':time.monotonic()-start}
Path('work/6129_global_frame_completion_audit.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
