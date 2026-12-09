from pathlib import Path
exec(Path('work/5816_minusone_global_flag_degree4_model.py').read_text())
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
import sympy as S,gzip
start=time.monotonic();zeroq=fmpq_poly([]);oneq=fmpq_poly([1]);R={i:{}for i in range(210)};rhs={i:[v.get(i,zeroq)for v in tv]for i in range(210)}
for j,v in enumerate(sv):
 for i,p in v.items():R[i][j]=p
# Normalize parameter content of columns, and the common target content.
column_contents={}
for j in range(435):
 g=zeroq
 for row in R.values():g=g.gcd(row.get(j,zeroq))
 if g:
  column_contents[j]=g
  for row in R.values():
   if j in row:row[j]//=g
pg=zeroq
for row in rhs.values():
 for p in row:pg=pg.gcd(p)
if pg:
 for i in rhs:rhs[i]=[p//pg for p in rhs[i]]
print('PARAMETER_CONTENT_NORMALIZATION','columns',len(column_contents),'maxdegree',max(g.degree()for g in column_contents.values()),'target_content',pg,flush=True)
records=[];stopped='no_unit'
for count in range(210):
 columns={}
 for row in R.values():
  for c in row:columns[c]=columns.get(c,0)+1
 choices=[((len(row)-1)*(columns[c]-1),len(row),i,c)for i,row in R.items()for c,p in row.items()if p.degree()==0]
 if not choices:break
 _,_,r,c=min(choices);pivot=R[r][c][0];pr=R[r].copy();pb=rhs[r][:];affected=[]
 for i,row in R.items():
  if i==r or c not in row:continue
  scale=row[c]/pivot;affected.append((i,scale))
  for j,p in pr.items():
   val=row.get(j,zeroq)-scale*p
   if val:row[j]=val
   elif j in row:del row[j]
  rhs[i]=[a-scale*b for a,b in zip(rhs[i],pb)]
 records.append({'row':r,'column':c,'pivot':pivot,'coefficients':pr,'rhs':pb,'eliminations':affected});del R[r];del rhs[r]
 if count%20==0:
  terms=sum(len(p)for row in R.values()for p in row.values());degrees=max((p.degree()for row in R.values()for p in row.values()),default=-1);print('POLYNOMIAL_UNIT_PREFIX',len(records),'remainingrows',len(R),'nnz',sum(len(row)for row in R.values()),'terms',terms,'maxdegree',degrees,'seconds',time.monotonic()-start,flush=True)
  if terms>600000 or degrees>150 or time.monotonic()-start>60:stopped='complexity_guard';break
out={'status':'PARTIAL_POLYNOMIAL_UNIT_ELIMINATION_NOT_MEMBERSHIP','unit_pivots':len(records),'remaining_rows':len(R),'remaining_columns':len({j for row in R.values()for j in row}),'stop_reason':stopped,'seconds':time.monotonic()-start};Path('work/5820_polynomial_unit_prefix_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
# Preserve a compact exact residual for the next bounded field step.
def enc(p):return list(map(str,p.coeffs()))
state={'column_contents':{str(j):enc(p)for j,p in column_contents.items()},'target_content':enc(pg),'R':{str(i):{str(j):enc(p)for j,p in row.items()}for i,row in R.items()},'rhs':{str(i):[enc(p)for p in row]for i,row in rhs.items()},'records':[{'row':v['row'],'column':v['column'],'pivot':str(v['pivot']),'coefficients':{str(j):enc(p)for j,p in v['coefficients'].items()},'rhs':[enc(p)for p in v['rhs']],'eliminations':[[i,enc(p)]for i,p in v['eliminations']]}for v in records]}
with gzip.GzipFile('work/5820_polynomial_unit_prefix_state.json.gz','wb',mtime=0)as f:f.write(json.dumps(state,separators=(',',':')).encode())
