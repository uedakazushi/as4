"""Polynomial equations for the flat six, without dividing pilot rank factors.

The three pivot coefficients are nonzero QQ*k, so these equations define
the fixed flat-six image at every k!=0. Membership below is diagnostic only.
"""
from pathlib import Path
import hashlib,json,math,struct,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
started=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));six=json.load(open('work/5906_conditional_six_free_model.json'));free=six['free_indices'];piv=[i for i in range(9)if i not in free];assert piv==[2,4,5];G=[]
for s in six['images']:
    row=[pc.constant(0)]*6
    for e,c in fmpq_mpoly(s,ctx).to_dict().items():assert sum(e[:6])==1;j=next(i for i in range(6)if e[i]);row[j]+=pc.from_dict({e[6:]:c})
    G.append(row)
for i,j in enumerate(free):assert G[j]==[k if h==i else pc.constant(0)for h in range(6)]
B=[]
for p in piv:
    row=[pc.constant(0)]*9;row[p]=k
    for j,h in enumerate(free):row[h]-=G[p][j]
    den=math.lcm(*(int(c.denominator)for v in row for c in v.to_dict().values()));row=[v*den for v in row];gg=math.gcd(*(abs(int(c))for v in row for c in v.to_dict().values()));row=[v/gg for v in row];B.append(row)
assert all(not sum((B[i][j]*G[j][h]for j in range(9)),pc.constant(0))for i in range(3)for h in range(6))
data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and(ns,nt)==(708,9);pos=16;records=[];source_cols=[];targets=[]
for j in range(ns+nt):
    begin=pos;key,nr=struct.unpack_from('<II',data,pos);pos+=8;col={}
    for _ in range(nr):
        word,nn=struct.unpack_from('<QI',data,pos);pos+=12;dd={}
        for _ in range(nn):e,nc=struct.unpack_from('<II',data,pos);pos+=8;co=int(data[pos:pos+nc]);pos+=nc;assert e>>16==0;dd[(e&255,e>>8)]=co
        col[word]=pc.from_dict(dd)
    if j<ns:records.append(data[begin:pos]);source_cols.append(col)
    else:targets.append(col)
assert pos==len(data);new=[]
for row in B:
    col={}
    for c,target in zip(row,targets):
        for word,p in target.items():col[word]=col.get(word,pc.constant(0))+c*p
    new.append({word:p for word,p in col.items()if p})
path=Path('work/6594_original_nine_flat_B_source.bin')
with path.open('wb')as f:
    f.write(struct.pack('<IIII',magic,0,708,3))
    for r in records:f.write(r)
    for i,col in enumerate(new):
        f.write(struct.pack('<II',8000+i,len(col)))
        for word,p in sorted(col.items()):
            f.write(struct.pack('<QI',word,len(p)))
            for e,c in sorted(p.to_dict().items()):assert c.denominator==1;bs=str(int(c)).encode();f.write(struct.pack('<II',int(e[0])|(int(e[1])<<8),len(bs)));f.write(bs)
rows=sorted(set().union(*(set(c)for c in source_cols+new)));trials=[]
for prime,ka,ta,label in[(1000000007,8,9,'generic'),(1000000007,2,6*pow(7,-1,1000000007)%1000000007,'pilot_rankdrop_k2'),(1000000009,3,3*pow(2,-1,1000000009)%1000000009,'pilot_rankdrop_k3')]:
    def evaluate(col):
        out={}
        for word,p in col.items():out[word]=sum(int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(ka,int(e[0]),prime)*pow(ta,int(e[1]),prime)for e,c in p.to_dict().items())%prime
        return[out.get(r,0)for r in rows]
    src=[evaluate(c)for c in source_cols];rank=nmod_mat(src,prime).rank();aug=nmod_mat(src+[evaluate(c)for c in new],prime).rank();trial={'label':label,'prime':prime,'k':ka,'tau':ta,'source_rank':rank,'augmented_rank':aug,'all_three_targets_membership_diagnostic':rank==aug};trials.append(trial);print('FINITE_ORIGINAL_NINE_PB_ONLY',trial,flush=True)
r={'status':'EXACT_FLAT_SIX_DEFINING_B_ROWS_AND_ORIGINAL_NINE_PB_INPUT_ONLY_NOT_NECESSITY','B_rows':[[str(p)for p in row]for row in B],'pivot_columns':piv,'free_columns':free,'pivot_coefficients':[str(B[i][p])for i,p in enumerate(piv)],'B_G6_zero_all18components':True,'full_flat_six_kernel_all_k_unit_by_unit_pivots':True,'all708_sources_byte_unchanged':True,'raw_Pw_input_sha256':hashlib.sha256(data).hexdigest(),'output_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'finite_trials_only':trials,'scope':'Original construction L3 remains an assumption; no original B necessity or AS exclusion claimed by these diagnostics. No pilot H division is used.','seconds':time.monotonic()-started};Path('work/6594_original_nine_flat_B_targets.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
