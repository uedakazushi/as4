from pathlib import Path
exec(Path('work/5525_generic_K_deformation_point_model.py').read_text())
from flint import fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
p=1009;im=469;pc=F.context;rr=json.load(open('work/5529_K_deformation_four_patch_factor_cover.json'));source=rr['common_bad_components']
def rat(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def pol(q,at):return sum(rat(c)*pow(at[0],int(ex[0]),p)*pow(at[1],int(ex[1]),p)for ex,c in q.to_dict().items())%p
def ev(v,at):return(pol(v.real,at)+im*pol(v.imag,at))*pow(pol(v.den,at),-1,p)%p
def rankA4(at):
 rs=[[ev(v,at)for v in row]for row in R];rows=[]
 for j in range(6):
  for a,b in itertools.product(range(4),repeat=2):
   for shift in range(3):
    row=[0]*256
    for ab in range(16):row[(16*ab+4*a+b)if shift==0 else(64*a+4*ab+b)if shift==1 else(64*a+16*b+ab)]=rs[ab][j]
    rows.append(row)
 return int(nmod_mat(rows,p).rank())
reports=[]
for ci,s in enumerate(source):
 q=fmpq_mpoly(s,pc);ats=[]
 for kv in range(1,p):
  if kv in[1,2]or(kv*kv-2)%p==0:continue
  cs=[0]*(int(q.degrees()[0])+1)
  for ex,c in q.to_dict().items():cs[int(ex[0])]=(cs[int(ex[0])]+rat(c)*pow(kv,int(ex[1]),p))%p
  if len(cs)==1:
   roots=[2,3,4]if cs[0]==0 else[]
  else:
   assert len(cs)==3
   if cs[2]:
    sq=S.sqrt_mod((cs[1]*cs[1]-4*cs[0]*cs[2])%p,p,all_roots=True);roots=[(-cs[1]+int(rt))*pow(2*cs[2],-1,p)%p for rt in sq]
   else:roots=[-cs[0]*pow(cs[1],-1,p)%p]if cs[1]else[]
  for uv in roots:
   if uv in[0,1,p-1]:continue
   zz=(kv+2*pow(kv,-1,p))%p;dd=((zz-2)**4*(uv+1)**2-64*uv*(zz-3)**2)%p
   if not dd:continue
   try:rank=rankA4((uv,kv))
   except(ZeroDivisionError,ValueError):continue
   ats.append({'u':uv,'k':kv,'rank':rank,'A4_dimension':256-rank});print('BAD_COMPONENT_A4',ci,ats[-1],time.monotonic()-st,flush=True)
   if len(ats)>=3:break
  if len(ats)>=3:break
 reports.append({'component':s,'samples':ats})
Path('work/5530_K_deformation_bad_components_A4_probe.json').write_text(json.dumps({'status':'DISCOVERY_ONLY_BAD_COMPONENT_A4_FINITE_FIELD_RANKS','prime':p,'imag':im,'reports':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
