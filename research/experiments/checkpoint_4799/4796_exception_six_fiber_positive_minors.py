from pathlib import Path
import json,struct,time
from flint import nmod_mat
st=time.monotonic();rec=json.load(open('work/4795_complete_exception_split_fiber.json'));prime=rec['prime'];fibers=rec['fibers'];power=[]
for a in fibers:power.append([[pow(a[v],k,prime) for k in range(256)] for v in ['x','y']])
f=Path('work/4789_tzero_full_residual_ZZ.bin').open('rb');r32=lambda:struct.unpack('<I',f.read(4))[0];assert [r32() for j in range(4)]==[0x4153344B,0,344,0];keys=[];rows=set();columns=[]
for j in range(344):
 key,n=r32(),r32();keys.append(key);values=[{} for k in range(6)]
 for i in range(n):
  row,nn=struct.unpack('<QI',f.read(12));rows.add(row);vv=[0]*6
  for k in range(nn):
   ex,ln=r32(),r32();co=int(f.read(ln))%prime;a,b=ex&255,(ex>>8)&255
   for u in range(6):vv[u]=(vv[u]+co*power[u][0][a]*power[u][1][b])%prime
  for u in range(6):values[u][row]=vv[u]
 columns.append(values)
assert not f.read();rows=sorted(rows);matrices=[nmod_mat([[c[u].get(r,0) for c in columns] for r in rows],prime) for u in range(6)];ranks=[int(M.rank()) for M in matrices];print('ALL_SIX_ORIGINAL_RESIDUAL_GF_SOURCE_RANKS',ranks,time.monotonic()-st,flush=True);assert ranks==[78]*6;M=matrices[0];R,rk=M.rref();cp=[next(j for j in range(344) if R[i,j]) for i in range(78)];T=nmod_mat([[M[i,j] for i in range(len(rows))] for j in cp],prime);RR,rk=T.rref();rp=[next(j for j in range(len(rows)) if RR[i,j]) for i in range(78)];dets=[int(nmod_mat([[M[i,j] for j in cp] for i in rp],prime).det()) for M in matrices];assert all(dets),dets;norm=1
for d in dets:norm=norm*d%prime
assert norm;report={'status':'PASS_ALL_SIX_SPLIT_EXCEPTION_FIBERS_SAME78_MINOR_NONZERO','prime':prime,'s':rec['s'],'fibers':fibers,'all_ranks_GF_only':ranks,'positive_minor_source_keys':[keys[j] for j in cp],'positive_minor_row_keys':[rows[i] for i in rp],'all_six_determinants':dets,'full_six_fiber_product_norm':norm,'scope':'NONZERO local minor only. Exact generic source rank upper78 still required before inferring local QQ membership.','seconds':time.monotonic()-st};Path('work/4796_exception_six_fiber_positive_minors.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],dets,norm,report['seconds'],flush=True)
