"""Ten actual quadrics, all 21 rows, for generic K necessity.
Remaining closed coefficient curves are recorded, not silently inverted.
"""
from pathlib import Path
import hashlib,json,math,struct,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
started=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));V=list(ctx.gens()[:6]);lit=json.load(open('work/5935_six_marker_rank_one_pencil.json'));model=json.load(open('work/5906_conditional_six_free_model.json'));Q=[fmpq_mpoly(s,ctx)for s in model['quadrics']];P=fmpq_mpoly(model['P'],ctx)
def emb(p):return ctx.from_dict({(0,)*6+e:c for e,c in p.to_dict().items()})
Dk=k*(k+fmpq(1,2));Ktilde=ctx.constant(0)
for j,c in enumerate(lit['K_coefficients']):
    n,d=fmpq_mpoly(c['n'],pc),fmpq_mpoly(c['d'],pc);assert not Dk%d;Ktilde+=emb(n*(Dk//d))*V[j]
point=[];Dq=pc.constant(1)
for c in lit['bad_Pzero_point']:
    n,d=fmpq_mpoly(c['n'],pc),fmpq_mpoly(c['d'],pc);g=n.gcd(d);n//=g;d//=g;point.append((n,d));Dq=Dq//Dq.gcd(d)*d
Dq/=Dq.leading_coefficient();qhat=[n*(Dq//d)for n,d in point];pivot=lit['kernel_pivot'];assert pivot==0 and qhat[0]==Dq
assert not P.compose(*([emb(q)for q in qhat]+list(ctx.gens()[6:])))
ids=lit['source_quadric_indices'];targets=[Ktilde*(emb(Dq)*V[r['linear_index']]-emb(qhat[r['linear_index']])*V[0])for r in lit['K_times_five_linear_identities']]
def norm(p):
    den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g,fmpq(den,g)
normed=[norm(p)for p in[Q[j]for j in ids]+targets];polys=[p for p,u in normed];scales=[u for p,u in normed];records=[]
for p in polys:
    out={}
    for e,c in p.to_dict().items():assert sum(e[:6])==2 and c.denominator==1 and e[6]<256 and e[7]<256;row=sum(int(a)<<(4*j)for j,a in enumerate(e[:6]));out.setdefault(row,{})[int(e[6])|(int(e[7])<<8)]=int(c)
    records.append(out)
rows=sorted(set().union(*(set(c)for c in records)));assert len(rows)==21;prime=1000000007
def ev(dd):return sum(c*pow(8,e&255,prime)*pow(9,e>>8,prime)for e,c in dd.items())%prime
rr,rank=nmod_mat([[ev(c.get(r,{}))for r in rows]for c in records[:10]],prime).rref();assert rank==10;minor=[rows[next(j for j in range(len(rows))if rr[i,j])]for i in range(10)]
prefix=Path('work/6552_general_K_small_quadric_actual_frame')
with prefix.with_suffix('.bin').open('wb')as f:
    f.write(struct.pack('<IIII',0x41533447,10,21,5));f.write(struct.pack('<'+'I'*15,*(ids+[7000+j for j in range(5)])));f.write(struct.pack('<'+'Q'*10,*minor))
    for col in records:
        f.write(struct.pack('<I',len(col)))
        for row,dd in sorted(col.items()):
            f.write(struct.pack('<QI',row,len(dd)))
            for e,c in sorted(dd.items()):bs=str(c).encode();f.write(struct.pack('<II',e,len(bs)));f.write(bs)
with Path(str(prefix)+'_proposal.txt').open('w')as f:
    for h,r in enumerate(lit['K_times_five_linear_identities']):
        for j,c in enumerate(r['lift']):
            n=fmpq_mpoly(c['n'],pc)*Dk*Dq*scales[10+h]/scales[j];d=fmpq_mpoly(c['d'],pc);g=n.gcd(d);n//=g;d//=g;f.write('('+str(n)+')/('+str(d)+');\n')
Path('work/6552_general_K_small_quadric_frame.json').write_text(json.dumps({'status':'EXACT_10_QUADRIC_21_ROW_GENERIC_K_FRAME_AND_PROPOSAL_REQUIRES_INTEGER_CHECK_AND_CLOSED_DOMAIN_AUDIT','Dk':str(Dk),'Ktilde':str(Ktilde),'Dq':str(Dq),'qhat':list(map(str,qhat)),'P_qhat_zero_exactly':True,'source_ids':ids,'frame_sha256':hashlib.sha256(prefix.with_suffix('.bin').read_bytes()).hexdigest(),'seconds':time.monotonic()-started},indent=2)+'\n');print('GENERIC_K_SMALL_FRAME_READY',time.monotonic()-started,flush=True)
