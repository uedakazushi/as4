from pathlib import Path
import json,gzip,re
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,nmod_mat
prime=1019;ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));txt=Path('work/6145_full_axis_original_495.txt').read_text();K=[[0,0]for _ in range(12)];K[10]=[1,0];K[11]=[0,1]
for index in range(1,11):
 p=fmpq_mpoly(re.search(r'^G\['+str(index)+r'\]=(.*)$',txt,re.M).group(1),ctx);row=[0]*12
 for ex,c in p.to_dict().items():assert sum(ex)==1;j=next(j for j in range(12)if ex[j]);row[j]=int(c)%prime
 pivot=next(j for j in range(10)if row[j]);assert row[pivot]==1 and all(not row[j]for j in range(10)if j!=pivot)
 K[pivot]=[(-row[10])%prime,(-row[11])%prime]
known=json.load(open('work/6141_axis_xzero_fibre.json'));Lvalues=[]
for text in known['construction_linears']:
 p=fmpq_mpoly(text,ctx);value=[0,0]
 for ex,c in p.to_dict().items():
  assert sum(ex)==1;j=next(j for j in range(12)if ex[j]);co=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
  value=[(a+co*b)%prime for a,b in zip(value,K[j])]
 Lvalues.append(value)
pc=fmpq_mpoly_ctx.get(('k','tau'));plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];res=[]
for j,row in enumerate(plane):
 v=list(K[j])
 for entry,h in zip(row,[4,5,11]):
  co=fmpq_mpoly(entry['n'],pc)(-2,fmpq(-1,2))/fmpq_mpoly(entry['d'],pc)(-2,fmpq(-1,2));c=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime;v=[(a-c*b)%prime for a,b in zip(v,K[h])]
 res.append(v)
report={'status':'FINITE_PRIME_AXIS_SATURATED_LINE_VS_CONSTRUCTION_L_AND_PARENT_PLANE_ONLY','prime':prime,'two_coordinate_line_K12':K,'construction_three_L_on_line':Lvalues,'parent_plane_residual_rows':res,'parent_plane_residual_rank':nmod_mat(res,prime).rank(),'scope':'FiniteprimeCASlineproposalcomparisononly. Notchar0necessity/candidateexhaustiveness/growthproof.','line_is_in_parent_plane':not any(any(v)for v in res)}
Path('work/6152_axis_finite_line_comparisons.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
