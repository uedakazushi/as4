from pathlib import Path
import json,gzip,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
pc=fmpq_mpoly_ctx.get(('k','tau'));k,t=pc.gens();zero=pc.constant(0);G6data=json.load(open('work/5906_conditional_six_free_model.json'));archive=Path('research/experiments/checkpoint_5950/5906_conditional_six_free_model.json.gz');assert json.loads(gzip.decompress(archive.read_bytes()))==G6data
parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_closed_flat_six_exclusion.json'));assert hashlib.sha256(archive.read_bytes()).hexdigest()==parent['pinned_sha256'][str(archive)]
def linear(images,n,prefix):
 c=fmpq_mpoly_ctx.get(tuple(prefix+str(i)for i in range(n))+('k','tau'));out=[]
 for text in images:
  row=[zero]*n
  for e,q in fmpq_mpoly(text,c).to_dict().items():
   assert sum(e[:n])==1;j=next(i for i in range(n)if e[i]);row[j]+=pc.from_dict({e[n:]:q})
  out.append(row)
 return out
G6=linear(G6data['images'],6,'v');free=G6data['free_indices'];assert all(G6[j]==[k if h==i else zero for h in range(6)]for i,j in enumerate(free));Bdata=json.load(open('work/6594_original_nine_flat_B_targets.json'));B=[[fmpq_mpoly(x,pc)for x in row]for row in Bdata['B_rows']];piv=Bdata['pivot_columns'];assert all(not sum((B[i][j]*G6[j][h]for j in range(9)),zero)for i in range(3)for h in range(6));diag=[]
for i in range(3):
 for j in range(3):
  x=B[i][piv[j]]
  if i!=j:assert not x
  else:q=x//k;assert q and q.total_degree()==0 and q*k==x;diag.append(str(x))
G9data=json.load(open('work/5889_double_surface_conditional_model.json'));G9=linear(G9data['restricted12top_scaled'],9,'w');Ldata=json.load(open('work/6428_fresh_descended_original_L.json'));L=[[fmpq_mpoly(x,pc)for x in r['descended_L_coefficients']]for r in Ldata['reports']];assert all(not sum((L[i][j]*G9[j][h]for j in range(12)),zero)for i in range(3)for h in range(9));frame=[list(x)for x in G9];frame[0]=[a+2*b for a,b in zip(G9[0],G9[7])];assert all(frame[j]==[k if h==i else zero for h in range(9)]for i,j in enumerate(G9data['free']));M=[list(x)for x in L]
for row in M:row[7]-=2*row[0]
A=[[r[j]for j in[7,2,10]]for r in M];d=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);assert d and(d//k**3).total_degree()==0
import sympy as S
r=S.symbols('r',nonzero=True);kk=r**3;x=(kk+2)/r;y=(2*kk+1)/r**2;Delta=x*x*y*y-4*x**3-4*y**3+18*x*y-27;assert S.cancel(Delta)==0
out={'status':'PASS_ORIGINAL_L_FULL_NINE_KERNEL_B_FULL_SIX_KERNEL_PARENT785_SAME_FRAME_AND_TZERO_DISCRIMINANT_IDENTITY','original_L_pivot_determinant':str(d),'original_L_G9_all27_zero':True,'G9_sheared_free9_block_kI':True,'B_G6_all18_zero':True,'B_pivot_coefficients':diag,'G6_free6_block_kI':True,'same_full_G6_mathematical_data_as_frozen_parent785':True,'parent785_G6_archive_sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'original_double_root_Tzero_Delta_identically_zero':True,'Tzero_exclusion_parent':'C-SCALAR-QUARTER-TWO-POINT-BALANCED-NONDEG-FORM-I-TZERO-ALL-CLOSED-CLASSIFICATION','scope':'Kernel and frozen-frame binding only. OriginalL andoriginalPB identities separate. Othercoefficientexclusionparents andformalpermanentintegration still required for allclosed AS theorem.'};Path('work/7149_kernel_and_parent_flat6_binding.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
