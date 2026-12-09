from pathlib import Path
import json,time,struct
from flint import fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
start=time.monotonic();pc=fmpz_mpoly_ctx.get(('k','tau'));r=json.load(open('work/6058_original_Pf_residual.json'));proposal=json.load(open('work/6051_compact_GB_candidate_degree4.json'));priority=proposal['variable_priority'];LM=[]
for g in proposal['generators']:LM.append(max((tuple(m)for m,p in g),key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))))
meta=json.load(open('work/6047_quartic_RREF_input.json'));rows=meta['all_monomial_keys'];exps=meta['all_monomial_exponents'];where={key:i for i,key in enumerate(rows)};rowof=lambda ex:sum(int(e)<<(4*j)for j,e in enumerate(ex));negative=next(i for i,m in enumerate(exps)if not any(all(a<=b for a,b in zip(l,m))for l in LM));data=Path('work/6041_single_A0_472source_all495rows.bin').read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,472,495,1);pos=16+4*(n+nt)+8*n;rawcols=[]
for j in range(473):
    count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
    for _ in range(count):
        key,nn=struct.unpack_from('<QI',data,pos);pos+=12;dd={}
        for _ in range(nn):
            e,ln=struct.unpack_from('<II',data,pos);pos+=8
            if j<433:dd[e]=int(data[pos:pos+ln])
            pos+=ln
        if j<433:col[key]=dd
    if j<433:rawcols.append(col)
assert pos==len(data)and len(rawcols)==433
lc=[fmpz_mpoly(next(p for m,p in g if tuple(m)==lm),pc)for g,lm in zip(proposal['generators'],LM)];rp=[(rowof(ex),fmpz_mpoly(p,pc))for ex,p in r['residual']];content=fmpz_mpoly(r['removed_global_content'],pc);prime=1009;chosen=None
for k,t in[(8,9),(27,7),(2,7),(5,13)]:
    if not content(k,t)or any(int(p(k,t))%prime==0 for p in lc):continue
    powers={};AA=[]
    for col in rawcols:
        v=[0]*495
        for key,dd in col.items():
            value=0
            for e,c in dd.items():
                if e not in powers:powers[e]=pow(k,e&255,prime)*pow(t,(e>>8)&255,prime)%prime
                value=(value+c*powers[e])%prime
            v[where[key]]=value
        AA.append(v)
    assert nmod_mat(AA,prime).rank()==433
    vv=[0]*495
    for key,p in rp:vv[where[key]]=int(p(k,t))%prime
    positive=nmod_mat(AA+[vv],prime).rank();assert positive==433,('RESIDUAL_POINT_NOT_IN_ORIGINAL_Q4',k,t,positive)
    bad=vv[:];bad[negative]=(bad[negative]+1)%prime;negative_rank=nmod_mat(AA+[bad],prime).rank();assert negative_rank==434
    chosen={'k':k,'tau':t,'original_Q_basis_rank':433,'with_actual_residual_rank':positive,'with_corrupted_standard_monomial_rank':negative_rank,'corrupted_standard_monomial':exps[negative]};break
assert chosen
report={'status':'PASS_RESIDUAL_POINT_MEMBERSHIP_AND_CORRUPTION_CONTROL_ONLY_NOT_GENERIC_PROOF','prime':prime,'record':chosen,'seconds':time.monotonic()-start};Path('work/6059_original_residual_point_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
