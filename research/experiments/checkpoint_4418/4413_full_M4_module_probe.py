from pathlib import Path
import sys,json
sys.path.insert(0,'code')
from univariate_M4_literal_normalization import normalize_localized_M4
from flint import fmpq_poly,nmod_mat
q=fmpq_poly([0,1]);ns,nt,cols,scales=normalize_localized_M4('work/4412_full_homogeneous_M4.bin',q);p=1009;at=2
rows=sorted({r for col in cols[:ns]for r,e in col},key=lambda r:(sum((r>>(4*j))&15 for j in range(7)),tuple(-((r>>(4*j))&15)for j in reversed(range(7)))),reverse=True)
cs=[]
for col in cols[:ns]:
 d={}
 for(row,e),c in col.items():d[row]=(d.get(row,0)+c*pow(at,e,p))%p
 cs.append(d)
M=nmod_mat([[c.get(row,0)for row in rows]for c in cs],p);R,rk=M.rref();piv=[next(j for j in range(len(rows))if R[i,j])for i in range(rk)];free=[rows[j]for j in range(len(rows))if j not in piv];assert rk==202 and len(rows)==210 and len(free)==8
print('GF_BASIS',free,[[((r>>(4*j))&15)for j in range(7)]for r in free],flush=True)
for r in free:assert ((r>>24)&15)>0
allcols=cols[:ns]+[{(r,0):1}for r in free];lines=['ring r=1009,qq,(c,dp);','short=0;option(redSB);','matrix MM[210][923];'];ids={r:j+1 for j,r in enumerate(rows)}
for j,col in enumerate(allcols,1):
 groups={}
 for(row,e),c in col.items():groups.setdefault(row,[]).append('('+str(c%p)+')'+('*qq^'+str(e)if e else''))
 for row,ts in groups.items():lines.append('MM['+str(ids[row])+','+str(j)+']='+'+'.join(ts)+';')
lines+=['module M=MM;','print("FULL_AUGMENTED_MODULE_READY");','module G=std(M);','matrix GM=matrix(G);','print("MODULE_G_COLUMNS="+string(ncols(GM)));','print("LEADING_COEFFICIENTS_BEGIN");','int jj;int ii;','for(jj=1;jj<=ncols(GM);jj++){for(ii=1;ii<=210;ii++){if(GM[ii,jj]!=0){print(string(ii)+":"+string(GM[ii,jj]));break;}}}','print("LEADING_COEFFICIENTS_END");','print("FULL_AUGMENTED_MODULE_DONE");','quit;'];Path('work/4413_full_augmented_GF_module.sing').write_text('\n'.join(lines)+'\n');Path('work/4413_full_augmented_basis.json').write_text(json.dumps({'status':'GF_PROPOSAL_ONLY','source_rank':rk,'row_keys':rows,'basis_monomial_keys':free,'source_normalizations':scales},indent=2)+'\n')
