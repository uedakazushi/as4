from pathlib import Path
import io,struct,math,json,time
from flint import nmod_mat
st=time.monotonic();f=io.BytesIO(Path('work/4348_full_QQ_linear_M4.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==1170 and nt==2;cols=[];scales=[]
for j in range(ns+nt):
 key,n=r32(),r32();ts=[]
 for _ in range(n):
  row,nn=r64(),r32()
  for _ in range(nn):
   e,ln=r32(),r32();c=int(f.read(ln));assert e<256;ts.append((row,e,c))
 shift=min((e for row,e,c in ts),default=0);content=math.gcd(*(abs(c)for row,e,c in ts))or 1;cols.append({(row,e-shift):c//content for row,e,c in ts});scales.append({'source_key':key,'removed_q_power':shift,'integer_content':content})
p=1000000007
for degree in [2]:
 sources=[{(row,e+k):c for (row,e),c in col.items()}for k in range(degree+1)for col in cols[:ns]];targets=[{(row,e+t):c for (row,e),c in col.items()}for t in range(3)for col in cols[ns:]];allcols=sources+targets;rows=sorted({r for col in allcols for r in col});nsource=len(sources);M=nmod_mat([[col.get(r,0)%p for col in allcols]for r in rows],p);R,rk=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];sourcepiv=[j for j in piv if j<nsource];targetrows=[i for i,j in enumerate(piv)if j>=nsource];members=[all(not R[i,nsource+j]for i in targetrows)for j in range(len(targets))];out={'degree_bound':degree,'rows':len(rows),'source_columns':nsource,'source_rank':len(sourcepiv),'augmented_rank':rk,'individual_target_memberships':[{'q_multiplier_power':j//2,'target_index':j%2,'member_GF':v}for j,v in enumerate(members)],'seconds':time.monotonic()-st};print(out,flush=True);Path('work/4394_degree_'+str(degree)+'_probe.json').write_text(json.dumps(out,indent=2)+'\n')
 powers=[next((t for t in range(3)if members[2*t+j]),None)for j in range(2)]
 if all(v is not None for v in powers):
  B=nmod_mat([[sources[j].get(r,0)%p for j in sourcepiv]for r in rows],p);E,rank=B.transpose().rref();rowids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];assert rank==len(sourcepiv);Path('work/4394_positive_basis.json').write_text(json.dumps({'degree_bound':degree,'target_q_powers':powers,'source_basis_indices':sourcepiv,'coefficient_row_keys':[list(rows[j])for j in rowids],'column_scales':scales},indent=2)+'\n');print('GF_POSITIVE_BASIS_EXPORTED',degree,powers,rank,flush=True);break
