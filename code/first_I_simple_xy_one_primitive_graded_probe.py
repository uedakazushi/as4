#!/usr/bin/env python3
"""NEW simple-root x=y=1 original P*L through bounded graded quotients.

At most40 independent rows per native fraction-free rref,300 columns,
120s and2GiB per call,600s whole stage. Finite selection is discovery;
all polynomial rref/change identities and reductions are exact over QQ(k).
"""
import hashlib,itertools,json,os,signal,subprocess,time
from pathlib import Path
from flint import fmpz_poly,nmod_mat
from first_I_univariate_fraction import UF,UZERO,UONE
import resource
from first_I_reflected_regular_points import ROOT
from first_I_tau24_A0_probe import ep,up,Z,ONE
from first_I_simple_xy_one_source import source_data
from first_I_cyclotomic_closed_point_lift import pivots
from exact_parameter_fraction import RF,ZERO,PC


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_simple_xy_one_primitive_graded_probe';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped graded-linear stage'
    def expired(a,b):raise TimeoutError('600-second graded-linear stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    records=[]
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    try:
        sources,targets,spec=source_data(scratch)
        priority=[10,7,2,1,5,8,6,4,0,3,9,11]
        key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
        mons={d:sorted({tuple(ix.count(j)for j in range(12))for ix in itertools.combinations_with_replacement(range(12),d)},key=key,reverse=True)for d in[2,3,4]}
        raw4=[tuple(ix.count(j)for j in range(12))for ix in itertools.combinations_with_replacement(range(12),4)]
        def add(a,b):return tuple(x+y for x,y in zip(a,b))
        def sub(a,b):return tuple(x-y for x,y in zip(a,b))
        def divides(a,b):return all(x<=y for x,y in zip(a,b))
        def encode(q):return [[list(m),c.encode()]for m,c in sorted(q.items(),key=lambda r:key(r[0]),reverse=True)]
        def clear(q):
            D=ONE
            for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
            integers={m:up(c.num)*(D//up(c.den))for m,c in q.items()if c};g=Z
            for a in integers.values():g=g.gcd(a)
            assert g
            return {m:a//g for m,a in integers.items()},D,g
        def rref(rows,monomials,label):
            n=len(rows);assert 0<n<=40 and len(monomials)+n<=300
            begin=time.monotonic();folder=scratch/label;folder.mkdir(exist_ok=True)
            A=[];clears=[]
            for q in rows:
                row,D,g=clear(q);A.append([row.get(m,Z)for m in monomials]);clears.append({'denominator':list(map(int,D.coeffs())),'content':list(map(int,g.coeffs()))})
            B=[[UF(p)for p in row]+[UONE if j==i else UZERO for j in range(n)]for i,row in enumerate(A)]
            width=len(monomials);rank=0;pivotcols=[];operations=[]
            print('PRIMITIVE_RREF_BEGIN',label,n,width,'seconds',time.monotonic()-start,flush=True)
            for j in range(width):
                assert time.monotonic()-begin<120,'primitive rref120-second cap'
                candidates=[i for i in range(rank,n)if B[i][j]]
                if not candidates:continue
                at=min(candidates,key=lambda i:(B[i][j].complexity(),sum(bool(v)for v in B[i])))
                B[rank],B[at]=B[at],B[rank];leading=B[rank][j]
                B[rank]=[v/leading for v in B[rank]]
                for i in range(n):
                    if i==rank or not B[i][j]:continue
                    co=B[i][j];B[i]=[v-co*w for v,w in zip(B[i],B[rank])]
                    assert max((v.complexity()for v in B[i]),default=0)<=16384,'primitive RF complexity16384'
                    assert time.monotonic()-begin<120,'primitive rref120-second cap'
                pivotcols.append(j);operations.append({'source_row':at,'column':j});rank+=1
                if rank%5==0:print('PRIMITIVE_RREF_PIVOTS',label,rank,'seconds',time.monotonic()-begin,flush=True)
                if rank==n:break
            assert rank==n
            basis=[];rowdens=[];integerrows=[];changes=[]
            for i,row in enumerate(B):
                D=ONE
                for v in row:D=D//D.gcd(v.den)*v.den
                ints=[v.num*(D//v.den)for v in row]
                assert D.degree()<=24000 and all(p.degree()<=24000 for p in ints)
                assert all(abs(int(c)).bit_length()<=40000 for p in ints for c in p.coeffs())
                for j in range(width):assert ints[j]==sum((ints[width+h]*A[h][j]for h in range(n)),Z),'full per-row positive integer identity'
                assert ints[pivotcols[i]]==D
                basis.append({m:RF(ep(v.num),ep(v.den))for m,v in zip(monomials,row)if v})
                rowdens.append(list(map(int,D.coeffs())));integerrows.append([list(map(int,p.coeffs()))for p in ints[:width]]);changes.append([list(map(int,p.coeffs()))for p in ints[width:]])
            rec={'label':label,'method':'univariate per-entry cross cancellation,independent row denominators','source_count':n,'monomial_count':width,'row_clears':clears,'row_denominators':rowdens,'integer_positive_basis_rows':integerrows,'integer_change_rows':changes,'all_integer_change_identities_exact':True,'basis':[encode(q)for q in basis],'pivot_columns':pivotcols,'operations':operations}
            records.append(rec);(folder/'verified.json').write_text(json.dumps(rec,indent=2)+'\n')
            print('PASS_PRIMITIVE_RREF',label,'maxden',max(len(p)-1 for p in rowdens),'seconds',time.monotonic()-start,flush=True)
            return basis
        Q=[]
        for i in range(15):
            row={}
            for j,c in sources[78*i].items():
                m=list(raw4[j]);m[0]-=2;assert min(m)>=0;row[tuple(m)]=RF(ep(c))
            Q.append(row)
        basis=rref(Q,mons[2],'Q2')
        def reduce(q,G,trace=False):
            answer=q.copy();history=[];heads=[max(g,key=key)for g in G];steps=0
            while True:
                choices=[m for m in answer if any(divides(lm,m)for lm in heads)]
                if not choices:break
                m=max(choices,key=key);j=next(i for i,lm in enumerate(heads)if divides(lm,m));shift=sub(m,heads[j]);a=answer.pop(m)
                if trace:history.append([j,list(shift),a.encode()])
                for mon,c in G[j].items():
                    if mon==heads[j]:continue
                    at=add(mon,shift);v=answer.get(at,ZERO)-a*c
                    assert v.complexity()<=16384,'graded RF complexity16384'
                    if v:answer[at]=v
                    else:answer.pop(at,None)
                steps+=1;assert steps<=5000 and time.monotonic()-start<600
            return answer,history
        def spair(i,j,G):
            hi,hj=max(G[i],key=key),max(G[j],key=key);lc=tuple(max(a,b)for a,b in zip(hi,hj));a,b=sub(lc,hi),sub(lc,hj)
            q={add(m,a):c for m,c in G[i].items()}
            for m,c in G[j].items():
                at=add(m,b);v=q.get(at,ZERO)-c
                if v:q[at]=v
                else:q.pop(at,None)
            return q
        def point_basis(G):
            for p in[1009,1013,1019]:
                for kval in range(4,35):
                    if all(int(c.den(kval,0))%p for q in G for c in q.values()):
                        return p,kval,[{m:int(c.num(kval,0))%p*pow(int(c.den(kval,0))%p,-1,p)%p for m,c in q.items()}for q in G]
            raise AssertionError('bounded good basis prime search')
        def finite_reduce(q,G,p):
            out=q.copy();heads=[max(g,key=key)for g in G]
            while True:
                choices=[m for m in out if any(divides(h,m)for h in heads)]
                if not choices:break
                m=max(choices,key=key);j=next(i for i,h in enumerate(heads)if divides(h,m));shift=sub(m,heads[j]);a=out.pop(m)
                for mon,c in G[j].items():
                    if mon==heads[j]:continue
                    at=add(mon,shift);v=(out.get(at,0)-a*c)%p
                    if v:out[at]=v
                    else:out.pop(at,None)
            return out
        def finite_spair(i,j,G,p):
            hi,hj=max(G[i],key=key),max(G[j],key=key);lc=tuple(max(a,b)for a,b in zip(hi,hj));a,b=sub(lc,hi),sub(lc,hj)
            q={add(m,a):c for m,c in G[i].items()}
            for m,c in G[j].items():
                at=add(m,b);v=(q.get(at,0)-c)%p
                if v:q[at]=v
                else:q.pop(at,None)
            return q
        for degree,label in[(3,'cubic_S'),(4,'quartic_S')]:
            heads=[max(q,key=key)for q in basis];pairs=[]
            for i in range(len(basis)):
                for j in range(i):
                    if sum(max(a,b)for a,b in zip(heads[i],heads[j]))==degree and any(min(a,b)for a,b in zip(heads[i],heads[j])):pairs.append((i,j))
            normal=[m for m in mons[degree]if not any(divides(h,m)for h in heads)]
            p,kval,finite=point_basis(basis)
            residual=[finite_reduce(finite_spair(i,j,finite,p),finite,p)for i,j in pairs]
            mat=nmod_mat([[q.get(m,0)for m in normal]for q in residual],p);chosen=pivots(mat.transpose())
            assert chosen and len(chosen)<=40
            positive=[];trace=[]
            for h in chosen:
                i,j=pairs[h];q,steps=reduce(spair(i,j,basis),basis,True);assert q
                positive.append(q);trace.append({'pair':[i,j],'reduction_trace':steps,'exact_residual':encode(q)})
            (scratch/(label+'_positive.json')).write_text(json.dumps({'prime':p,'k':kval,'chosen_pairs':trace,'normal_monomials':[list(m)for m in normal]},indent=2)+'\n')
            print('GRADED_SELECTED_S',degree,'from',len(pairs),'selected',len(chosen),'normal',len(normal),'seconds',time.monotonic()-start,flush=True)
            basis+=rref(positive,normal,label)
        heads=[max(q,key=key)for q in basis];normal=[m for m in mons[4]if not any(divides(h,m)for h in heads)]
        pf=[];pftraces=[]
        for j,s in enumerate(sources[1170:]):
            q={raw4[i]:RF(ep(c))for i,c in s.items()};rem,trace=reduce(q,basis,True)
            pf.append(rem);pftraces.append({'source':1170+j,'trace':trace,'residual':encode(rem)})
            print('GRADED_PF_REDUCED',j+1,'of',len(sources)-1170,'terms',len(rem),'seconds',time.monotonic()-start,flush=True)
        target_residuals=[];target_traces=[]
        for target in targets:
            tar={raw4[i]:RF(ep(c))for i,c in target.items()};tr,tt=reduce(tar,basis,True)
            target_residuals.append(tr);target_traces.append(tt)
        (scratch/'all_original_residuals.json').write_text(json.dumps({'Pf':pftraces,'target_traces':target_traces,'target_residuals':[encode(q)for q in target_residuals]},indent=2)+'\n')
        p,kval,fp=point_basis([q for q in pf if q])
        # Preserve original indices after dropping identically zero residues.
        ids=[j for j,q in enumerate(pf)if q];mat=nmod_mat([[fp[i].get(m,0)for m in normal]for i in range(len(ids))],p)
        selected=[ids[i]for i in pivots(mat.transpose())];assert 0<len(selected)<=40
        Pb=rref([pf[i]for i in selected],normal,'Pf_residual')
        final_traces=[]
        for tr in target_residuals:
            remainder,final_trace=reduce(tr,Pb,True);final_traces.append(final_trace)
            assert not remainder,'selected positive Q/Pf rows do not yet prove all three P*L'
        report={'status':'ORIGINAL_SIMPLE_XY_ONE_ALL_THREE_PL_IN_Q_PF_OVER_QQ_TAU',
                'records':records,'positive_basis_count':len(basis),'selected_original_Pf_sources':[1170+i for i in selected],
                'final_positive_traces':final_traces,'fresh_source_sha256':spec['fresh_source_sha256'],
                'all_intermediate_positive_identities_exact':True,'all_original_target_polynomial_coefficients_zero':True,
                'seconds':time.monotonic()-start,'limits':['Geometric generic x=y=1 only;the coefficient parameter is tau=t^2 after invertible t-power coordinate scaling;all actual denominator zeros remain open.','This is necessity of threeL only,not full candidate exhaustion,AS sufficiency or fullAS4.']}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:
        report={'status':'BOUNDED_PRIMITIVE_SIMPLE_XY_ONE_STOP_NO_ALL_THREE_L_PROOF','error':repr(e),'completed_rrefs':records,'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],repr(e),'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
