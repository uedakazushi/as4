from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
from univariate_M4_literal_normalization import normalize_localized_M4
from flint import fmpq_poly,nmod_mat
st=time.monotonic();q=fmpq_poly([0,1]);D=q*(q+1)*(q+25)*(9*q+1);ns,nt,cols,scales=normalize_localized_M4('work/4412_full_homogeneous_M4.bin',D);assert ns==915
proposal=json.load(open('work/4413_full_augmented_basis.json'));basiskeys=proposal['basis_monomial_keys'];rowkeys=proposal['row_keys'];targetkeys=[r for r in rowkeys if r not in basiskeys];assert len(targetkeys)==202
cols=cols[:ns]+[{(r,0):1}for r in basiskeys];ns=len(cols);assert ns==923
p=1000000007;degree=int(sys.argv[1])if len(sys.argv)>1 else 6
sources=[{(row,e+k):c for(row,e),c in col.items()}for k in range(degree+1)for col in cols];targets=[{(row,e):int(c)for e,c in enumerate((D**power).coeffs())if c}for power in [1,2,3]for row in targetkeys]
rows=sorted({r for col in sources+targets for r in col});nsource=len(sources);print('GF_FULL_AUGMENTED_READY',degree,len(rows),nsource,len(targets),time.monotonic()-st,flush=True)
M=nmod_mat([[col.get(r,0)%p for col in sources+targets]for r in rows],p);R,rk=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];sourcepiv=[j for j in piv if j<nsource];targetrows=[i for i,j in enumerate(piv)if j>=nsource];members=[all(not R[i,nsource+j]for i in targetrows)for j in range(len(targets))];powers=[next((t for t in [1,2,3]if members[(t-1)*202+j]),None)for j in range(202)];summary={'status':'GF_PROPOSAL_ONLY','degree_bound':degree,'rows':len(rows),'source_columns':nsource,'source_rank':len(sourcepiv),'augmented_rank':rk,'targets_member_by_D_power':[sum(members[j*202:(j+1)*202])for j in range(3)],'seconds':time.monotonic()-st};print(summary,flush=True);Path('work/4420_degree_'+str(degree)+'_report.json').write_text(json.dumps(summary,indent=2)+'\n')
if all(t is not None for t in powers):
 B=nmod_mat([[sources[j].get(r,0)%p for j in sourcepiv]for r in rows],p);E,rank=B.transpose().rref();rowids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];assert rank==len(sourcepiv);out={'degree_bound':degree,'D_coefficients':[str(c)for c in D.coeffs()],'source_basis_indices':sourcepiv,'coefficient_row_keys':[list(rows[j])for j in rowids],'source_column_scales':scales[:915],'basis_monomial_keys':basiskeys,'target_monomial_keys':targetkeys,'target_D_powers':powers};Path('work/4420_full_positive_basis.json').write_text(json.dumps(out,indent=2)+'\n');print('GF_FULL_POSITIVE_BASIS_EXPORTED',rank,{t:powers.count(t)for t in set(powers)},time.monotonic()-st,flush=True)
