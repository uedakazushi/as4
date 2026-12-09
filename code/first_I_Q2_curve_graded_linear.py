#!/usr/bin/env python3
"""Q2 critical curve:positive graded bases and original residual preparation.

At most40 independent rows per native fraction-free rref,300 columns,
120s and2GiB per call,600s whole stage. Finite selection is discovery;
all polynomial rref/change identities and reductions are exact over QQ(k).
"""
import hashlib,itertools,json,os,signal,subprocess,time
from pathlib import Path
from flint import fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_tau24_A0_probe import source_data_substitution,ep,up,Z,ONE
from first_I_cyclotomic_closed_point_lift import pivots
from exact_parameter_fraction import RF,ZERO,PC


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q2_curve_graded_linear';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped graded-linear stage'
    def expired(a,b):raise TimeoutError('600-second graded-linear stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    records=[]
    try:
        sources,target,spec,substitution=source_data_substitution(scratch,fmpz_poly([2,4,6]),fmpz_poly([0,2,1]))
        priority=[7,1,5,8,6,2,4,0,3]
        key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
        mons={d:sorted({tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),d)},key=key,reverse=True)for d in[2,3,4]}
        raw4=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)]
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
        env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
        env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'rref'
        subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',
                        str(ROOT/'code/first_I_bounded_univariate_rref.cpp'),lib,'-lgmp','-o',str(binary)],
                       env=env,check=True,timeout=30)
        def rref(rows,monomials,label):
            n=len(rows);assert 0<n<=40 and len(monomials)+n<=300
            folder=scratch/label;folder.mkdir(exist_ok=True);A=[];clears=[]
            for row in rows:
                a,D,g=clear(row);A.append([a.get(m,Z)for m in monomials]);clears.append({'denominator':list(map(int,D.coeffs())),'content':list(map(int,g.coeffs()))})
            path=folder/'input.txt';dest=folder/'output.txt'
            def line(p):return str(len(p.coeffs()))+'  '+' '.join(map(str,p.coeffs()))+'\n'
            with path.open('w')as f:
                f.write(f'{n} {len(monomials)+n}\n')
                for i,row in enumerate(A):
                    for a in row:f.write(line(a))
                    for j in range(n):f.write(line(ONE if i==j else Z))
            print('GRADED_RREF_BEGIN',label,n,len(monomials),'seconds',time.monotonic()-start,flush=True)
            process=subprocess.run([str(binary),str(path),str(dest)],env=env,capture_output=True,text=True,timeout=min(120,600-(time.monotonic()-start)))
            (folder/'native.out').write_text(process.stdout+process.stderr)
            assert process.returncode==0,('bounded native rref failed',label,process.returncode)
            lines=dest.read_text().splitlines();nr,nc,rank=map(int,lines[0].split());assert nr==n and nc==len(monomials)+n and rank==n
            def read(s):a=list(map(int,s.split()));assert a[0]==len(a)-1;return fmpz_poly(a[1:])
            D=read(lines[1]);assert D
            flat=list(map(read,lines[2:]));assert len(flat)==n*nc
            B=[flat[i*nc:(i+1)*nc]for i in range(n)];basis=[]
            for i,row in enumerate(B):
                # Exact full integer polynomial identity for every coefficient.
                for j in range(len(monomials)):
                    assert row[j]==sum((row[len(monomials)+h]*A[h][j]for h in range(n)),Z),('positive rref row',label,i,j)
                lead=next(j for j,a in enumerate(row[:len(monomials)])if a)
                assert row[lead]==D
                basis.append({m:RF(ep(a),ep(D))for m,a in zip(monomials,row)if a})
            rec={'label':label,'source_count':n,'monomial_count':len(monomials),
                 'row_clears':clears,'native_denominator':list(map(int,D.coeffs())),
                 'all_integer_change_identities_exact':True,'basis':[encode(q)for q in basis],
                 'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                 'output_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}
            records.append(rec);(folder/'verified.json').write_text(json.dumps(rec,indent=2)+'\n')
            print('PASS_GRADED_RREF',label,'den_degree',D.degree(),'seconds',time.monotonic()-start,flush=True)
            return basis
        Q=[]
        for i in range(15):
            row={}
            for j,c in sources[45*i].items():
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
        for j,s in enumerate(sources[675:]):
            q={raw4[i]:RF(ep(c))for i,c in s.items()};rem,trace=reduce(q,basis,True)
            pf.append(rem);pftraces.append({'source':675+j,'trace':trace,'residual':encode(rem)})
            print('GRADED_PF_REDUCED',j+1,'of',len(sources)-675,'terms',len(rem),'seconds',time.monotonic()-start,flush=True)
        tar={raw4[i]:RF(ep(c))for i,c in target.items()};tr,tt=reduce(tar,basis,True)
        (scratch/'all_original_residuals.json').write_text(json.dumps({'Pf':pftraces,'target_trace':tt,'target_residual':encode(tr)},indent=2)+'\n')
        report={'status':'Q2_CURVE_POSITIVE_GRADED_BASES_AND_ORIGINAL_RESIDUALS_READY_NOT_PA0',
                'records':records,'positive_basis_count':len(basis),'normal_quartic_monomials':[list(m)for m in normal],
                'source_substitution':substitution,'fresh_source_sha256':spec['fresh_source_sha256'],
                'all_intermediate_positive_identities_exact':True,'seconds':time.monotonic()-start,
                'limits':['Target membership still requires a separate residual solve and original trace replay.','No generic or all-closed AS exclusion adopted.']}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],'basis',len(basis),'normal_quartics',len(normal),'seconds',time.monotonic()-start,flush=True);return report
        p,kval,fp=point_basis([q for q in pf if q])
        # Preserve original indices after dropping identically zero residues.
        ids=[j for j,q in enumerate(pf)if q];mat=nmod_mat([[fp[i].get(m,0)for m in normal]for i in range(len(ids))],p)
        selected=[ids[i]for i in pivots(mat.transpose())];assert 0<len(selected)<=40
        Pb=rref([pf[i]for i in selected],normal,'Pf_residual')
        remainder,final_trace=reduce(tr,Pb,True)
        assert not remainder,'selected positive Q/Pf rows do not yet prove PA0'
        report={'status':'ORIGINAL_TAU24_PA0_IN_Q_AND_PF_OVER_QQ_K_BY_GRADED_LINEAR_IDENTITIES',
                'records':records,'positive_basis_count':len(basis),'selected_original_Pf_sources':[675+i for i in selected],
                'final_positive_trace':final_trace,'fresh_source_sha256':spec['fresh_source_sha256'],
                'all_intermediate_positive_identities_exact':True,'all_original_target_polynomial_coefficients_zero':True,
                'seconds':time.monotonic()-start,'limits':['Geometric generic tau24 only;all nonzero rational denominators leave finitely many possible coefficient exceptions.','No all-closed AS exclusion or fullAS4 conclusion from this membership alone.']}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:
        report={'status':'BOUNDED_GRADED_LINEAR_STOP_NO_PA0_PROOF','error':repr(e),'completed_rrefs':records,'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],repr(e),'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
