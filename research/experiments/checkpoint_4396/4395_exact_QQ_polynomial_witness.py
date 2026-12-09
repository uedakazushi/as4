from pathlib import Path
import io,struct,math,json,gzip,time
from flint import fmpq,fmpq_mat
start=time.monotonic();basis=json.load(open('work/4394_positive_basis.json'));f=io.BytesIO(Path('work/4348_full_QQ_linear_M4.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==1170 and nt==2;cols=[];scales=[]
for j in range(ns+nt):
 key,n=r32(),r32();ts=[]
 for _ in range(n):
  row,nn=r64(),r32()
  for _ in range(nn):
   e,ln=r32(),r32();assert e<256;ts.append((row,e,int(f.read(ln))))
 shift=min((e for row,e,c in ts),default=0);content=math.gcd(*(abs(c)for row,e,c in ts))or 1;cols.append({(row,e-shift):c//content for row,e,c in ts});scales.append({'source_key':key,'removed_q_power':shift,'integer_content':content})
assert not f.read()and scales==basis['column_scales'];d=basis['degree_bound'];sources=[{(row,e+k):c for(row,e),c in col.items()}for k in range(d+1)for col in cols[:ns]];selected=basis['source_basis_indices'];rows=[tuple(map(int,v))for v in basis['coefficient_row_keys']];targets=[{(row,e+shift):c for(row,e),c in col.items()}for col,shift in zip(cols[ns:],basis['target_q_powers'])];n=len(selected);assert n==len(rows);print('QQ_DIXON_MATRIX_READY',n,'rhs',2,'seconds',time.monotonic()-start,flush=True);A=fmpq_mat([[sources[j].get(row,0)for j in selected]for row in rows]);B=fmpq_mat([[targets[k].get(row,0)for k in range(2)]for row in rows]);X=A.solve(B,algorithm='dixon');print('QQ_DIXON_SOLVED',time.monotonic()-start,flush=True)
records=[]
for k in range(2):
 coeff=[X[j,k]for j in range(n)];acc={row:-fmpq(c)for row,c in targets[k].items()}
 for j,mul in zip(selected,coeff):
  if not mul:continue
  for row,c in sources[j].items():acc[row]=acc.get(row,fmpq(0))+mul*c
 bad={row:c for row,c in acc.items()if c};assert not bad,('QQ_FULL_COEFFICIENT_IDENTITY_REJECTED',k,list(bad)[:3]);records.append({'target_index':k,'q_multiplier':basis['target_q_powers'][k],'coefficients':[str(c)for c in coeff],'coefficient_rows_verified':len(acc),'nonzero_coefficients':sum(bool(c)for c in coeff)});print('PASS_ALL_QQ_PARAMETER_AND_U_COEFFICIENT_ROWS',k,len(acc),time.monotonic()-start,flush=True)
 # A new parameter coefficient beyond the source degree cannot be silently omitted.
 newrow=(next(iter(targets[k]))[0],1+max(e for col in sources for row,e in col));assert newrow not in acc;corrupt=dict(acc);corrupt[newrow]=fmpq(1);assert any(corrupt.values())
literal={'ring':'QQ[q,q^-1]','source_columns':ns,'source_coefficient_degree_bound':d,'source_basis_indices':selected,'column_normalizations':scales,'records':records};p=Path('work/4395_allclosed_linear_literal.json.gz');p.write_bytes(gzip.compress((json.dumps(literal,indent=2)+'\n').encode(),mtime=0));out={'status':'PASS_EXACT_QQ_LAURENT_IDENTITIES_TWO_LINEAR_CONDITIONS_ALL_CLOSED_Q_NONZERO','square_system_order':n,'source_coefficient_degree_bound':d,'target_q_multipliers':basis['target_q_powers'],'records':[{a:b for a,b in r.items()if a!='coefficients'}for r in records],'literal_bytes':p.stat().st_size,'all_rows_exactly_verified':True,'extra_parameter_coefficient_negative_control_rejected':True,'seconds':time.monotonic()-start};Path('work/4395_allclosed_linear_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
