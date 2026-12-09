"""Add all original Pfaffians without dividing unknown parameter factors.
The old nine embedding is checked against fresh original L/Q/P data over
both parameters, before using any new source. This is source construction,
not a proof of B necessity.
"""
from pathlib import Path
import hashlib,json,math,struct,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();oldctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k','tau'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));W=list(ctx.gens()[:9]);k,tau=ctx.gens()[9:];zero=ctx.constant(0);pc=fmpq_mpoly_ctx.get(('k','tau'));source_path=Path('work/6428_fresh_two_parameter_original_source.json');source=json.load(open(source_path));nine=json.load(open('work/5889_double_surface_conditional_model.json'));images=[fmpq_mpoly(s,ctx)for s in nine['restricted12top_scaled']]
assert fmpq_mpoly(nine['embedding_common_denominator'],pc)==pc.gen(0)
L=json.load(open('work/6428_fresh_descended_original_L.json'));Lrows=[]
for r in L['reports']:
    row=[fmpq_mpoly(s,pc)for s in r['descended_L_coefficients']];Lrows.append(row)
    embedded=[ctx.from_dict({(0,)*9+e:c for e,c in p.to_dict().items()})for p in row]
    assert not sum((a*b for a,b in zip(embedded,images)),zero)
def det3(M):return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])
changed=[list(row)for row in Lrows]
for row in changed:row[7]-=2*row[0]
Ld=det3([[row[j]for j in[7,2,10]]for row in changed]);assert Ld
unit=pc.constant(1)
for factor,e in Ld.factor()[1]:
    assert factor/factor.leading_coefficient()in[pc.gen(0),pc.gen(1)],('NONUNIT_L_PIVOT_FACTOR',str(factor))

def normalize(p):
    if not p:return p,{'zero_source_not_divided':True}
    den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));shifts=[int(min(e[i]for e in p.monoms()))for i in[9,10]]
    p=ctx.from_dict({tuple(map(int,e[:9]))+(int(e[9])-shifts[0],int(e[10])-shifts[1]):c/g for e,c in p.to_dict().items()})
    return p,{'QQscale':str(den)+'/'+str(g),'k_tau_unit_powers_divided':shifts}
def canonical(p):
    p,u=normalize(p)
    if not p:return p,u
    lead=p.leading_coefficient();return p/lead,dict(u,final_QQ_leading_coefficient=str(lead))
Praw=fmpq_mpoly(source['P'],oldctx).compose(*(images+[k,tau]));Pn,Pu=canonical(Praw);oldP=fmpq_mpoly(nine['P'],ctx);On,Ou=canonical(oldP);assert Pn==On and Pn,'ORIGINAL_MAIN_P_NOT_A_QQ_K_TAU_UNIT_MULTIPLE_OF_OLD_NINE_P'
qchecks=[]
for i,(raw,prior)in enumerate(zip(source['quadrics'],nine['quadrics'])):
    p=fmpq_mpoly(raw,oldctx).compose(*(images+[k,tau]));a,ua=canonical(p);b,ub=canonical(fmpq_mpoly(prior,ctx));assert a==b,('ORIGINAL_QQ_K_TAU_UNIT_QUADRIC_MISMATCH',i);qchecks.append({'index':i,'raw_unit_normalizer':ua,'old_unit_normalizer':ub})
raw_path=Path('work/6594_original_nine_flat_B_source.bin');data=raw_path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and(ns,nt)==(708,3);at=16;records=[]
for j in range(ns+nt):
    begin=at;key,nr=struct.unpack_from('<II',data,at);at+=8
    for _ in range(nr):
        row,nn=struct.unpack_from('<QI',data,at);at+=12
        for _ in range(nn):e,nc=struct.unpack_from('<II',data,at);at+=8+nc
    records.append(data[begin:at])
assert at==len(data);out=Path('work/6602_original_nine_all495_Pf_flat_B_source.bin');normalizers=[]
with out.open('wb')as f:
    f.write(struct.pack('<IIII',magic,0,ns+495,nt))
    for rec in records[:ns]:f.write(rec)
    for index,text in enumerate(source['original_all495_Pf8']):
        p=fmpq_mpoly(text,oldctx).compose(*(images+[k,tau]));p,u=normalize(p);normalizers.append(u);groups={}
        for e,c in p.to_dict().items():assert sum(e[:9])==4 and c.denominator==1 and e[9]<256 and e[10]<256;word=sum(int(a)<<(4*j)for j,a in enumerate(e[:9]));groups.setdefault(word,{})[int(e[9])|(int(e[10])<<8)]=int(c)
        f.write(struct.pack('<II',20000+index,len(groups)))
        for word,dd in sorted(groups.items()):
            f.write(struct.pack('<QI',word,len(dd)))
            for e,c in sorted(dd.items()):bs=str(c).encode();f.write(struct.pack('<II',e,len(bs)));f.write(bs)
        if index%100==0:print('GENERAL_ORIGINAL_PF_ON_FULL_NINE',index,time.monotonic()-started,flush=True)
    for rec in records[ns:]:f.write(rec)
r={'status':'PASS_ALL_PARAMETER_ORIGINAL_L_Q_P_NINE_BINDING_AND_ALL495_PF_SOURCE_CONSTRUCTION_ONLY_NOT_B_NECESSITY','original_L_pivot_determinant':str(Ld),'original_L_pivot_only_k_tau_units':True,'full_nine_L_kernel_all_k_tau_units':True,'Praw_to_old_P_unit_normalizers':[Pu,Ou],'all15_original_Q_unit_binding':qchecks,'all495_original_Pf_normalizers_only_QQ_k_tau_units':normalizers,'all708_original_sources_and_three_PB_targets_byte_unchanged':True,'original_source_json_sha256':hashlib.sha256(source_path.read_bytes()).hexdigest(),'original_PB_source_sha256':hashlib.sha256(data).hexdigest(),'new_full_source_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'source_count':1203,'target_count':3,'output_bytes':out.stat().st_size,'scope':'Original construction L3 is still assumed. Source construction only; no target membership, originalB necessity or coefficient-surface AS absence proved.','seconds':time.monotonic()-started};Path('work/6602_all_original_Pf_general_nine_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],r['output_bytes'],flush=True)
