from pathlib import Path
import json,gzip,hashlib,time,io,itertools,functools,struct,textwrap,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
ROOT=Path('.');inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));st0=time.monotonic()
src=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.py').read_text();body=src.split('def verify_memberships():\n',1)[1].split("    lit=json.loads",1)[0];exec(compile(textwrap.dedent(body),'fresh_parent482_unit_prefix','exec'))
# Apply y=1/x and multiply each column by a nonzero Laurent monomial and rational scalar.
uc=fmpq_mpoly_ctx.get(('s','q','u'));xc=uc.gens()[0];uZ=uc.constant(0);converted={};scalings=[]
for key,col in cols.items():
 dd={}
 for row,poly in col.items():
  co={}
  for (ex,ey),c in poly.to_dict().items():
   e=int(ex)-int(ey);co[e]=co.get(e,fmpq(0))+c
  co={e:c for e,c in co.items()if c}
  if co:dd[row]=co
 shift=min((e for co in dd.values()for e in co),default=0);lcm=math.lcm(*(int(c.denominator)for co in dd.values()for c in co.values()))
 converted[key]={row:uc.from_dict({(e-shift,0,0):c*lcm for e,c in co.items()})for row,co in dd.items()};scalings.append({'source_key':key,'removed_x_power':shift,'integer_multiplier':lcm})
cols=converted;targets=[1665,1666,1667];keys=sorted(k for k in cols if k not in targets)+targets;ns=len(keys)-3;rows=sorted({r for col in cols.values()for r in col});prime=1000000007;point=2
vals={key:{r:sum(int(c)*pow(point,int(e[0]),prime)for e,c in q.to_dict().items())%prime for r,q in col.items()}for key,col in cols.items()}
cost=lambda key:(max((int(q.degrees()[0])for q in cols[key].values()),default=0),sum(len(q)for q in cols[key].values()),len(cols[key]),key)
order=sorted(keys[:ns],key=cost);M=nmod_mat([[vals[k].get(r,0)for k in order]for r in rows],prime);R,rank=M.rref();assert rank==73;bp=[next(j for j in range(ns)if R[i,j])for i in range(rank)];basis=[order[j]for j in bp];MT=nmod_mat([[vals[k].get(r,0)for r in rows]for k in basis],prime);RT,rk=MT.rref();rp=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];minorrows=[rows[j]for j in rp];A=nmod_mat([[vals[k].get(r,0)for k in basis]for r in minorrows],prime);det=int(A.det());rhs=nmod_mat([[vals[k].get(r,0)for k in targets]for r in minorrows],prime);sol=A.solve(rhs)
for r in rows:
 for i,key in enumerate(targets):assert sum(vals[k].get(r,0)*int(sol[j,i])for j,k in enumerate(basis))%prime==vals[key].get(r,0)
with Path('work/4198_xy_one_parent_residual.bin').open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,len(rows),3))
 for key in basis+targets:f.write(struct.pack('<I',key))
 for r in minorrows:f.write(struct.pack('<Q',r))
 for key in basis+targets:
  f.write(struct.pack('<I',len(cols[key])))
  for row,q in cols[key].items():
   dd=q.to_dict();f.write(struct.pack('<QI',row,len(dd)))
   for ex,c in dd.items():
    assert ex[1:]==(0,0)and ex[0]<256 and c.denominator==1;ss=str(c).encode();f.write(struct.pack('<II',ex[0],len(ss)));f.write(ss)
meta={'status':'FRESH_PARENT482_QQ_UNITS_AND_GF_UNIVARIATE_RESIDUAL_BASIS','rank':rank,'all_rows':len(rows),'basis':basis,'targets':targets,'minor_rows':minorrows,'prime':prime,'point':point,'determinant':det,'column_scalings':scalings,'seconds':time.monotonic()-st0};Path('work/4198_xy_one_parent_residual.json').write_text(json.dumps(meta,indent=2)+'\n');print('FRESH_PARENT482_XY_ONE_BASIS_READY',rank,len(rows),meta['seconds'],flush=True)
