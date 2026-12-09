#!/usr/bin/env python3
"""Positive graded rows for the different nine-variable threeL quotient.

Old bounds retained:40rows/300totalcolumns/120s per rref,600s/2GiB
whole,UFcomplexity16384,cleareddegree24000/coefficient40000bits.
The output is a degree4 rank atlas,not an unproved full Groebner basis.
"""
import itertools,json,resource,signal,time
from pathlib import Path
from flint import fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_univariate_fraction import UF,UZERO,UONE
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_xy_one_threeL_nine_source import source
from first_I_xy_one_positive_row_replay import Replay


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_xy_one_nine_four_quotient_blocks';scratch.mkdir(exist_ok=True);assert not(scratch/'report.json').exists();signal.signal(signal.SIGALRM,lambda a,b:(_ for _ in ()).throw(TimeoutError('600second whole stage')));signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));records=[]
    try:
        Q,Pf,P,spec=source();fixed=archive('research_inputs/first_I_xy_one_threeL_positive_prefix_and_bulk_selection_WIP.json.gz');assert fixed['source_sha256']==spec['fresh_source_sha256'];cache={r['label']:r for r in fixed['records']};guided=archive('research_inputs/first_I_xy_one_nine_four_block_selection_WIP.json');assert guided['source_sha256']==spec['fresh_source_sha256'];nf_fixed=archive('research_inputs/first_I_xy_one_nine_cached_Pf_prefix_inputs.json.gz');assert nf_fixed['source_sha256']==spec['fresh_source_sha256'];nf_cache={tuple(r['original_source_label']):r for r in nf_fixed['source_traces']};integer=Replay(Q,Pf,spec);priority=[1,4,6,5,3,0,2,7,8];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)));mons={d:sorted([tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),d)],key=key,reverse=True)for d in[2,3,4]};add=lambda a,b:tuple(x+y for x,y in zip(a,b));sub=lambda a,b:tuple(x-y for x,y in zip(a,b));divides=lambda a,b:all(x<=y for x,y in zip(a,b));enc=lambda c:[list(map(int,c.num.coeffs())),list(map(int,c.den.coeffs()))];encode=lambda q:[[list(m),enc(c)]for m,c in sorted(q.items(),key=lambda v:key(v[0]),reverse=True)]
        def rref(rows,monomials,label):
            begin=time.monotonic();n=len(rows);assert 0<n<=40 and len(monomials)+n<=300;A=[];clears=[]
            for q in rows:
                den=fmpz_poly([1])
                for c in q.values():den=den//den.gcd(c.den)*c.den
                integers={m:c.num*(den//c.den)for m,c in q.items()};content=fmpz_poly([])
                for c in integers.values():content=content.gcd(c)
                assert content;A.append([integers.get(m,fmpz_poly([]))//content for m in monomials]);clears.append({'denominator':list(map(int,den.coeffs())),'content':list(map(int,content.coeffs()))})
            if label in cache:
                record=cache[label];assert record['source_count']==n and record['monomial_count']==len(monomials)and record['row_clears']==clears;basis=[]
                for i,item in enumerate(record['all_integer_positive_rows']):
                    den=fmpz_poly(item['row_denominator']);integers=list(map(fmpz_poly,item['integer_row']));w=list(map(fmpz_poly,item['integer_change']));assert all(integers[j]==sum((w[k]*A[k][j]for k in range(n)),fmpz_poly([]))for j in range(len(monomials)));row={m:UF(c,den)for m,c in zip(monomials,integers)if c};encoded={tuple(m):UF(fmpz_poly(c[0]),fmpz_poly(c[1]))for m,c in record['basis'][i]};assert row==encoded and row[max(row,key=key)]==UONE;basis.append(row)
                records.append(record);print('NINE_POSITIVE_PREFIX_INTEGER_REPLAY',label,'seconds',time.monotonic()-start,flush=True);return basis
            B=[[UF(c)for c in row]+[UONE if i==j else UZERO for j in range(n)]for i,row in enumerate(A)];rank=0;pivotcols=[];print('NINE_POSITIVE_RREF_BEGIN',label,n,len(monomials),'seconds',time.monotonic()-start,flush=True)
            for j in range(len(monomials)):
                assert time.monotonic()-begin<120,'rref120seconds';candidates=[i for i in range(rank,n)if B[i][j]]
                if not candidates:continue
                at=min(candidates,key=lambda i:(B[i][j].complexity(),sum(bool(c)for c in B[i])));B[rank],B[at]=B[at],B[rank];pivot=B[rank][j];B[rank]=[c/pivot for c in B[rank]]
                for i in range(n):
                    if i==rank or not B[i][j]:continue
                    c=B[i][j];B[i]=[x-c*y for x,y in zip(B[i],B[rank])];assert max(v.complexity()for v in B[i])<=16384,'UFcomplexity16384';assert time.monotonic()-begin<120,'rref120seconds'
                pivotcols.append(j);rank+=1
                if rank==n:break
            assert rank==n;basis=[];identities=[]
            for i,row in enumerate(B):
                den=fmpz_poly([1])
                for c in row:den=den//den.gcd(c.den)*c.den
                integers=[c.num*(den//c.den)for c in row];assert den.degree()<=24000 and all(c.degree()<=24000 for c in integers);assert all(abs(int(a)).bit_length()<=40000 for c in integers for a in c.coeffs());w=integers[len(monomials):]
                assert all(integers[j]==sum((w[k]*A[k][j]for k in range(n)),fmpz_poly([]))for j in range(len(monomials)));assert integers[pivotcols[i]]==den;basis.append({m:c for m,c in zip(monomials,row)if c});identities.append({'row_denominator':list(map(int,den.coeffs())),'integer_row':[list(map(int,c.coeffs()))for c in integers[:len(monomials)]],'integer_change':[list(map(int,c.coeffs()))for c in w]})
            record={'label':label,'source_count':n,'monomial_count':len(monomials),'row_clears':clears,'all_integer_positive_rows':identities,'basis':list(map(encode,basis)),'pivot_columns':pivotcols};records.append(record);(scratch/(label+'.json')).write_text(json.dumps(record,indent=2)+'\n');print('NINE_POSITIVE_RREF_PASS',label,'seconds',time.monotonic()-start,flush=True);return basis
        division_cache={}
        def reduce(q,G,trace=False):
            if not q:return{},[]
            degree=sum(next(iter(q)));token=(id(G),len(G),degree)
            if token not in division_cache:
                heads=[max(g,key=key)for g in G];rules={}
                for m in mons[degree]:
                    j=next((j for j,h in enumerate(heads)if divides(h,m)),None)
                    if j is None:continue
                    shift=sub(m,heads[j]);rules[m]=(j,shift,[(add(mon,shift),a)for mon,a in G[j].items()if mon!=heads[j]])
                division_cache[token]=rules
            rules=division_cache[token];out=q.copy();history=[];steps=0
            for m in mons[degree]:
                if m not in out or m not in rules:continue
                j,shift,tail=rules[m];c=out.pop(m)
                if trace:history.append([j,list(shift),enc(c)])
                for at,a in tail:
                    v=out.get(at,UZERO)-c*a;assert v.complexity()<=16384,'UFcomplexity16384'
                    if v:out[at]=v
                    else:out.pop(at,None)
                steps+=1;assert steps<=5000 and time.monotonic()-start<600
            return out,history
        def spair(i,j,G):
            a,b=max(G[i],key=key),max(G[j],key=key);lc=tuple(max(x,y)for x,y in zip(a,b));u,v=sub(lc,a),sub(lc,b);out={add(m,u):c for m,c in G[i].items()}
            for m,c in G[j].items():
                at=add(m,v);value=out.get(at,UZERO)-c
                if value:out[at]=value
                else:out.pop(at,None)
            return out
        def good_sample(G):
            for p in[1009,1013,1019]:
                for t in[9,5,3,1,7,11,13,17]:
                    if all(int(c.den(t))%p for g in G for c in g.values()):return p,t
            raise AssertionError('bounded proper point search')
        def finite(q,p,t):return {m:int(c.num(t))%p*pow(int(c.den(t))%p,-1,p)%p for m,c in q.items()if int(c.num(t))%p}
        def finite_reduce(q,G,p):
            out=q.copy();heads=[max(g,key=key)for g in G]
            while True:
                choices=[m for m in out if any(divides(h,m)for h in heads)]
                if not choices:break
                m=max(choices,key=key);j=next(i for i,h in enumerate(heads)if divides(h,m));shift=sub(m,heads[j]);c=out.pop(m)
                for mon,a in G[j].items():
                    if mon==heads[j]:continue
                    at=add(mon,shift);v=(out.get(at,0)-c*a)%p
                    if v:out[at]=v
                    else:out.pop(at,None)
            return out
        basis=rref(Q,mons[2],'Q2');traces=[]
        stage=fixed['positive_S_pairs'][0];positive=[];items=[];heads=[max(g,key=key)for g in basis];normal=[m for m in mons[3]if not any(divides(h,m)for h in heads)]
        for i,j in stage['pairs']:
            raw=spair(i,j,basis);q,trace=reduce(raw,basis,True);assert q;positive.append(q);items.append({'pair':[i,j],'exact_reduction_trace':trace,'positive_residual':encode(q)})
        traces.append({'degree':3,'selected_pairs':items});basis+=rref(positive,normal,'S3');prefix_count=len(basis);pftr=[];block_basis=[]
        def original(label):
            if label[0]=='Pf':return Pf[label[1]]
            assert label[0]=='Q';return {add(m,tuple(label[2])):c for m,c in Q[label[1]].items()}
        assert len(basis)==38;blocks=[]
        for selection in guided['blocks']:
            block=selection['block'];columns=list(map(tuple,selection['column_order']));positive=[];current_traces=[]
            for label in selection['source_labels']:
                if tuple(label)in nf_cache:
                    saved=nf_cache[tuple(label)];q={tuple(m):UF(fmpz_poly(c[0]),fmpz_poly(c[1]))for m,c in saved['positive_residual']};trace=saved['prefix_exact_reduction_trace'];terms=[(basis[k],tuple(shift),integer.scalar(c))for k,shift,c in trace];integer.trace(original(label),q,terms,'cached'+str(label))
                else:q,trace=reduce(original(label),basis,True)
                linear=[]
                for previous,rows in enumerate(blocks):
                    pivots=list(map(tuple,guided['blocks'][previous]['pivot_monomials']))
                    for j,m in enumerate(pivots):
                        c=q.pop(m,UZERO)
                        if not c:continue
                        linear.append([previous,j,enc(c)])
                        for mon,a in rows[j].items():
                            if mon==m:continue
                            v=q.get(mon,UZERO)-c*a;assert v.complexity()<=16384
                            if v:q[mon]=v
                            else:q.pop(mon,None)
                assert q and all(m in columns for m in q);positive.append(q);item={'original_source_label':label,'block':block,'prefix_exact_reduction_trace':trace,'previous_block_linear_reductions':linear,'positive_residual':encode(q)};pftr.append(item);current_traces.append(item);print('FOUR_BLOCK_EXACT_SOURCE',label,'block',block,'seconds',time.monotonic()-start,flush=True)
            (scratch/('block'+str(block)+'_inputs.json')).write_text(json.dumps({'source_traces':current_traces,'positive_inputs':list(map(encode,positive))},indent=2)+'\n');new=rref(positive,columns,'quotient4block'+str(block));assert len(new)==selection['size'];assert all(row.get(m,UZERO)==int(i==j)for i,row in enumerate(new)for j,m in enumerate(columns[:len(new)]));blocks.append(new)
        assert list(map(len,blocks))==[9,9,12,11];report={'status':'FOUR_QUOTIENT_BLOCK_POSITIVE_NINE_RANK471_AND_BOUNDARY330_ATLAS','fresh_source':spec,'guided_selection':guided,'records':records,'positive_S_traces':traces,'selected_original_source_traces':pftr,'prefix_basis_count':38,'prefix_standard_degree4_monomials':guided['normal_degree4_monomials'],'source_degree4_rank_lower':471,'boundary_degree4_rank_lower':330,'cached_source_traces_checked_as_full_integer_polynomial_identities':integer.counts,'generic_uniform_rank_upper_dependency':'C-FIRST-I-XY-ONE-GEOMETRIC-GENERIC-ORIGINAL-PUNIT-AS-EXHAUSTION','limits':['Closed rank and emptyv11boundary require every actual source-change denominator to be aunit.','Allclosed candidate exhaustion additionally requires the specialized dualquotient lowerbound and constructed12flat scheme.']};signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as error:
        report={'status':'STOP_CONDITIONAL_NINE_POSITIVE_GRADED_STAGE','error':repr(error),'completed_rrefs':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],repr(error),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':compute()
