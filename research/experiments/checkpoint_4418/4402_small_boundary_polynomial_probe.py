from pathlib import Path
import io,struct,math,json,time,sys
from flint import nmod_mat,fmpq,fmpq_poly
st=time.monotonic();f=io.BytesIO(Path('work/4400_small_boundary_M4.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==810 and nt==6
q=fmpq_poly([0,1]);D=q*(q+1)*(q+25)*(9*q+1)*(4*q+1);cols=[];scales=[]
for j in range(ns+nt):
 key,n=r32(),r32();raw={}
 for _ in range(n):
  row,nn=r64(),r32();dd={}
  for _ in range(nn):
   e,ln=r32(),r32();dd[e]=int(f.read(ln))
  raw[row]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
 vals=list(raw.values());h=vals[0]if vals else fmpq_poly([1])
 for v in vals[1:]:
  h=h.gcd(v)
  if h.degree()==0:break
 allowed=fmpq_poly([1]);rest=h
 while rest.degree()>0:
  g=rest.gcd(D)
  if g.degree()==0:break
  allowed*=g;rest,rr=divmod(rest,g);assert not rr
 normalized={}
 for row,v in raw.items():
  z,rr=divmod(v,allowed);assert not rr;normalized[row]=z
 lc=math.lcm(*(int(c.denominator)for v in normalized.values()for c in v.coeffs()))
 content=math.gcd(*(abs(int(c*lc))for v in normalized.values()for c in v.coeffs())) or 1
 cols.append({(row,e):int(c*lc)//content for row,v in normalized.items()for e,c in enumerate(v.coeffs())if c});scales.append({'source_key':key,'removed_allowed_q_polynomial':[str(c)for c in allowed.coeffs()],'integer_multiplier':lc,'integer_content':content})
assert not f.read();p=1000000007
for degree in [int(sys.argv[1])if len(sys.argv)>1 else 2]:
 sources=[{(row,e+k):c for(row,e),c in col.items()}for k in range(degree+1)for col in cols[:ns]]
 # Test the normalized targets and their allowed-localization multiples.
 target_multiplier=[fmpq_poly([1]),D,D**2];targets=[]
 for mult in target_multiplier:
  for col in cols[ns:]:
   out={}
   for(row,e),c in col.items():
    for k,z in enumerate(mult.coeffs()):
     if z:out[row,e+k]=out.get((row,e+k),0)+c*int(z)
   targets.append({r:c for r,c in out.items()if c})
 rows=sorted({r for col in sources+targets for r in col});nsource=len(sources);print('GF_MATRIX_READY',degree,len(rows),nsource,flush=True);M=nmod_mat([[col.get(r,0)%p for col in sources+targets]for r in rows],p);R,rk=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];sourcepiv=[j for j in piv if j<nsource];targetrows=[i for i,j in enumerate(piv)if j>=nsource];members=[all(not R[i,nsource+j]for i in targetrows)for j in range(len(targets))];record={'degree_bound':degree,'rows':len(rows),'source_columns':nsource,'source_rank':len(sourcepiv),'augmented_rank':rk,'target_memberships':members,'seconds':time.monotonic()-st};print(record,flush=True);Path('work/4402_degree_'+str(degree)+'_report.json').write_text(json.dumps(record,indent=2)+'\n');powers=[next((t for t in range(3)if members[t*nt+j]),None)for j in range(nt)]
 if all(v is not None for v in powers):
  B=nmod_mat([[sources[j].get(r,0)%p for j in sourcepiv]for r in rows],p);E,rank=B.transpose().rref();rowids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];assert rank==len(sourcepiv);Path('work/4402_positive_basis.json').write_text(json.dumps({'degree_bound':degree,'target_D_powers':powers,'D_coefficients':[str(c)for c in D.coeffs()],'source_basis_indices':sourcepiv,'coefficient_row_keys':[list(rows[j])for j in rowids],'column_scales':scales,'normalized_columns':[[[int(r),int(e),int(c)]for(r,e),c in col.items()]for col in cols]},indent=2)+'\n');print('GF_POSITIVE_BASIS_EXPORTED',degree,powers,rank,flush=True)
