#!/usr/bin/env python3
"""Finite coefficient ansatz for a positive H4 identity over QQ[k,tau].

Sparse row hashing and modular pivots are DISCOVERY ONLY. Every original
coefficient and all70 polynomial divisibilities must pass in QQ before
any candidate is saved. This does not enlarge any NF or Groebner cap.
"""
import hashlib,itertools,json,math,random,signal,time
from flint import fmpq,fmpz,fmpq_mat,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_H4_curve_linear_ansatz';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'stage_report.json').exists(),'do not repeat unchanged stopped/completed ansatz stage'
    def expired(signum,frame):raise TimeoutError('600-second exact H4 coefficient ansatz')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);inp=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile'];pc=fmpq_mpoly_ctx.get(('k','tau'));k,t=pc.gens();H=fmpq_mpoly(inp['H4'],pc);Q=[{tuple(m):fmpq_mpoly(s,pc)for m,s in q['coefficients']}for q in inp['quadrics']];T={tuple(m):fmpq_mpoly(s,pc)for m,s in inp['target']['coefficients']};m2=[tuple(ix.count(j)for j in range(5))for ix in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(ix.count(j)for j in range(5))for ix in itertools.combinations_with_replacement(range(5),4)];attempts=[];prime=1009
    try:
        for KW,KD in[(6,2),(10,5)]:
            assert time.monotonic()-start<500,'reserve for exact solve and full replay';rows={};columns=[];layout=[];nnz=0
            def put(cells,metadata):
                nonlocal nnz
                clear=math.lcm(*(int(v.denominator)for v in cells.values()));out={}
                for key,v in cells.items():
                    if key not in rows:rows[key]=len(rows)
                    value=int(v*clear);assert abs(value).bit_length()<=1024;out[rows[key]]=value
                nnz+=len(out);assert nnz<=5000000,'five million original coefficient cells';columns.append(out);layout.append(dict(metadata,clear=clear))
            for qi,q in enumerate(Q):
                for a in range(KW+1):
                    for b in range(3):
                        pieces={m:((c*k**a*t**b)%H).to_dict()for m,c in q.items()}
                        for shift in m2:
                            cells={}
                            for m,dd in pieces.items():
                                vm=tuple(x+y for x,y in zip(m,shift))
                                for e,c in dd.items():cells[vm,tuple(map(int,e))]=c
                            put(cells,{'kind':'Q','quadric':qi,'v_monomial':shift,'parameter_monomial':[a,b]})
            nQ=len(columns)
            for a in range(KD+1):
                for b in range(3):
                    cells={}
                    for m,c in T.items():
                        for e,v in ((-c*k**a*t**b)%H).to_dict().items():cells[m,tuple(map(int,e))]=v
                    put(cells,{'kind':'D','parameter_monomial':[a,b]})
            nc=len(columns);nr=len(rows);assert nc<=4000 and nr<=15000;np=min(nr,nc+256);rng=random.Random(590154+KW);mapping=[]
            for i in range(nr):
                if np==nr:mapping.append([(i,1)])
                else:
                    a,b=rng.sample(range(np),2);mapping.append([(a,rng.choice([-1,1])),(b,rng.choice([-1,1]))])
            projected=[]
            for col in columns:
                dd={}
                for r,c in col.items():
                    for h,s in mapping[r]:dd[h]=dd.get(h,0)+s*c
                projected.append({i:c for i,c in dd.items()if c})
            print('H4_ANSATZ_MATRIX_READY','bounds',KW,KD,'original_rows',nr,'projected_rows',np,'columns',nc,'nnz',nnz,'seconds',time.monotonic()-start,flush=True)
            M=nmod_mat(np,nc,prime)
            for j,col in enumerate(projected):
                for i,c in col.items():M[i,j]=c%prime
            R,rank=M.rref();piv=[next(j for j in range(nc)if R[i,j])for i in range(rank)];freeD=[j for j in range(nQ,nc)if j not in piv];summary={'weight_k_degree':KW,'weight_tau_degree':2,'D_k_degree':KD,'D_tau_degree':2,'original_rows':nr,'projected_rows':np,'columns':nc,'nnz':nnz,'modular_rank':int(rank),'dependent_D_columns':len(freeD)};attempts.append(summary);print('H4_ANSATZ_MODULAR_RANK',summary,'seconds',time.monotonic()-start,flush=True)
            if not freeD:continue
            free=freeD[0];basis=nmod_mat([[M[i,j]for i in range(np)]for j in piv],prime);RR,rk=basis.rref();rr=[next(j for j in range(np)if RR[i,j])for i in range(rk)];assert rk==rank
            AA=fmpq_mat([[projected[j].get(i,0)for j in piv]for i in rr]);BB=fmpq_mat([[-projected[free].get(i,0)]for i in rr]);print('H4_ANSATZ_EXACT_DIXON_BEGIN',rank,'seconds',time.monotonic()-start,flush=True);sol=AA.solve(BB,algorithm='dixon');assert AA*sol==BB
            x=[fmpq(0)]*nc
            for i,j in enumerate(piv):x[j]=sol[i,0]
            x[free]=fmpq(1);clear=fmpz(1)
            for q in x:clear=clear.lcm(q.denominator)
            assert clear.bit_length()<=200000,'finite ansatz scalar denominator gate';IX=[fmpz(q.numerator)*(clear//q.denominator)for q in x];res=[fmpz(0)for i in range(nr)]
            for col,w in zip(columns,IX):
                if w:
                    for i,c in col.items():res[i]+=w*c
            errors=sum(bool(v)for v in res);print('H4_ANSATZ_ALL_ORIGINAL_COEFFICIENTS','errors',errors,'of',nr,'seconds',time.monotonic()-start,flush=True)
            if errors:summary['full_QQ_replay_failed_rows']=errors;continue
            wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5))+('k','tau'));weights=[{}for i in range(7)];dco={}
            for md,w in zip(layout,IX):
                if not w:continue
                c=w*md['clear'];a,b=md['parameter_monomial']
                if md['kind']=='D':dco[a,b]=dco.get((a,b),fmpz(0))+c
                else:
                    key=tuple(md['v_monomial'])+(a,b);q=md['quadric'];weights[q][key]=weights[q].get(key,fmpz(0))+c
            D=pc.from_dict(dco);W=[wc.from_dict(d)for d in weights];assert D and int(D.degrees()[1])<=2
            # Independent full polynomial multiplication,not the compressed
            # coefficient matrix or its modular rank calculation.
            def polynomial(table):return wc.from_dict({tuple(m)+tuple(e):c for m,text in table['coefficients']for e,c in fmpq_mpoly(text,pc).to_dict().items()})
            target=polynomial(inp['target']);embedD=wc.from_dict({(0,)*5+e:c for e,c in D.to_dict().items()});full=sum((w*polynomial(q)for w,q in zip(W,inp['quadrics'])),wc.constant(0))-embedD*target;groups={}
            for e,c in full.to_dict().items():groups.setdefault(e[:5],{})[e[5:]]=c
            for m in m4:
                value=pc.from_dict(groups.get(m,{}));q,r=divmod(value,H);assert not r and q*H==value
            assert any(fmpq_mpoly(text,pc)%H for m,text in inp['target']['coefficients']),'changed target coefficient must be observable';assert time.monotonic()-start<600;signal.alarm(0)
            candidate={'status':'EXACT_GENERIC_H4_POSITIVE_POLYNOMIAL_IDENTITY_REQUIRES_ADOPTION','D':str(D),'Q_weights':list(map(str,W)),'source_profile_sha256':hashlib.sha256((ROOT/'research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz').read_bytes()).hexdigest(),'all_original_coefficient_rows_zero':True,'all70_independent_polynomial_divisibilities':True,'attempts':attempts};(scratch/'candidate.json').write_text(json.dumps(candidate,indent=2)+'\n');(scratch/'stage_report.json').write_text(json.dumps({'status':candidate['status'],'seconds':time.monotonic()-start,'attempts':attempts},indent=2)+'\n');print(candidate['status'],'seconds',time.monotonic()-start,flush=True);return candidate
        raise RuntimeError('finite two-bound H4 polynomial ansatz exhausted')
    except BaseException as e:
        report={'status':'NO_GENERIC_H4_POSITIVE_IDENTITY','error':str(e),'seconds':time.monotonic()-start,'attempts':attempts};(scratch/'stage_report.json').write_text(json.dumps(report,indent=2)+'\n');raise

if __name__=='__main__':run()
