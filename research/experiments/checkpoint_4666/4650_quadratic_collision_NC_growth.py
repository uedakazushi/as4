from pathlib import Path
exec(compile(Path('work/4648_diagonal_quadratic_collision_candidates.py').read_text().split('# Permit confluent')[0],'critical_quadratic_original_setup','exec'))

def quotient(rows,ncols):
 piv={};basisrows=[]
 for ri,raw in enumerate(rows):
  row=dict(raw)
  for p,b in piv.items():
   co=row.get(p,z)
   if co:
    for j,v in b.items():row[j]=row.get(j,z)-co*v
    row={j:v for j,v in row.items() if v}
  if not row:continue
  p=min(row);iv=o/row[p];row={j:c*iv for j,c in row.items()};piv[p]=row;basisrows.append(ri)
 free=[j for j in range(ncols) if j not in piv];coords={j:{k:o} for k,j in enumerate(free)}
 for p,row in reversed(list(piv.items())):
  acc={}
  for j,c in row.items():
   if j==p:continue
   for k,v in coords[j].items():acc[k]=acc.get(k,z)-c*v
  coords[p]={k:v for k,v in acc.items() if v}
 for row in rows:
  acc={}
  for j,c in row.items():
   for k,v in coords[j].items():acc[k]=acc.get(k,z)+c*v
  assert all(not c for c in acc.values())
 return coords,{'rank':len(piv),'dimension':len(free),'free_columns':free,'source_basis_rows':basisrows,'all_original_rows_zero':True}

rels=[[(i,j,R[4*i+j][ell]) for i in range(4) for j in range(4) if R[4*i+j][ell]] for ell in range(6)];dims=[1,4];mult={i:{i:o} for i in range(4)};reports=[]
for degree in range(2,7):
 rows=[]
 for prefix in range(dims[degree-2]):
  for rel in rels:
   row={}
   for i,j,c in rel:
    for a,v in mult[4*prefix+i].items():row[4*a+j]=row.get(4*a+j,z)+c*v
   rows.append({j:v for j,v in row.items() if v})
 mult,report=quotient(rows,4*dims[-1]);dims.append(report['dimension']);reports.append(report);print('QUADRATIC_COLLISION_ORIGINAL_NC_GROWTH',degree,dims[-1],time.monotonic()-st,flush=True)
 result={'status':'EXACT_QUADRATIC_COLLISION_NC_GROWTH','scope':'All hquadratic constructed candidates at both roots2n²+n−5=0; no whole original candidate exhaustiveness assertion','dimensions':dims,'degree_records':reports,'seconds':time.monotonic()-st};Path('work/4650_quadratic_collision_NC_growth.json').write_text(json.dumps(result,indent=2)+'\n')
 if dims[-1]>(degree+1)*(degree+2)*(degree+3)//6:break
