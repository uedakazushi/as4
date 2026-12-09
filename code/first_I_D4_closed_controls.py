#!/usr/bin/env python3
"""All actual old-A0 and new-D4-pencil controls on its rational graph.

Old quartic basis denominators are not added:outside the old A0 poles its
original proof is regular. The new sharp466 upper bound closes the finite
control fields. All new pencil/flag/Pf units are explicit polynomials.
"""
import hashlib,json,math,signal,time
from flint import fmpq,fmpq_poly,fmpz_poly,fmpz_mpoly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly,nmod_mat
from sympy import primerange
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_degree4_rank_syzygies import sources,matrix_at,minor_record
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_tau24_A0_probe import ep,up,Z,ONE
from exact_parameter_fraction import RF,PC

A=fmpz_poly([1,2,-6,2,1]);B=fmpz_poly([0,1,0,1]);X=fmpz_poly([0,1])


def inventory(model):
    qc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','u'));cache={}
    def text(s):
        if s not in cache:
            q=fmpq_mpoly(s,qc);D=max((int(b)for a,b in q.to_dict()),default=0);C=math.lcm(*(int(c.denominator)for c in q.coeffs()))if q else 1
            n=sum((int(c*C)*X**int(a)*A**int(b)*B**(D-int(b))for(a,b),c in q.to_dict().items()),Z);cache[s]=RF(ep(n),ep(C*B**D))
        return cache[s]
    Stexts=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    excluded=[up(text(s).num)for s in Stexts]+[B,fmpz_poly([1,1,1])]
    excluded += [up(text(s).num)for s in['tau-24','k*tau-2*k-2','2*k-tau+2','k^2+k*tau-6*k+1']]
    for s in archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]:
        f=fmpz_mpoly(s,PC);d=int(f.degrees()[0]);ref=PC.from_dict({(d-a,b):c for(a,b),c in f.to_dict().items()});excluded += [up(text(s).num),up(text(str(ref)).num)]
    controls={};candidates={};new=[]
    def integer(q):
        if isinstance(q,fmpz_poly):return q
        q=fmpq_poly(q);D=math.lcm(*(int(c.denominator)for c in q.coeffs()))if q else 1;return fmpz_poly([int(c*D)for c in q.coeffs()])
    def add(label,q,kind='old_A0'):
        p=integer(q);assert p,('identically zero D4 control',label)
        if kind=='new_pencil':new.append({'label':label,'polynomial':list(map(int,p.coeffs()))})
        key=tuple(map(int,p.coeffs()))
        if key in controls:controls[key]['origins'].append(label);return
        c,ff=p.factor();prod=fmpz_poly([c]);factors=[]
        for f,e in ff:
            prod*=f**e;drop=any(q and not q%f for q in excluded);factors.append({'polynomial':list(map(int,f.coeffs())),'exponent':int(e),'already_excluded':drop})
            if not drop:candidates.setdefault(tuple(map(int,f.coeffs())),[]).append(label)
        assert prod==p;controls[key]={'origins':[label],'polynomial':list(key),'factors':factors}
    for r in archive('certificates/first_I_global_AS_coefficient_support.json.gz')['squarefree_AS_necessary_support']:
        p=up(text(r['polynomial']).num)
        if not p:
            assert r['polynomial']=='k^4 - k^3*tau + 2*k^3 - 6*k^2 - k*tau + 2*k + 1'and r['origins']==['pencil_and_A0_gate_40'];continue
        add('complete_original_A0_post_'+r['polynomial'],p)
    saved=archive('certificates/first_I_D4_closed_exclusion.json.gz');cert=saved['certificate'];pencil=cert['positive_pencil'];minors=cert['pencil_minors'];flags=cert['kernel_flags']['records'];kval=679;prime=1009
    def dec(c):return fmpq_poly(list(map(fmpq,c)))
    def at(c):
        v=c(kval);assert int(v.denominator)%prime;return int(v.numerator)%prime*pow(int(v.denominator),-1,prime)%prime
    def univ(s):
        p=fmpq_mpoly(s,uc);out=[fmpq_poly([])]*max(1,int(p.degrees()[1])+1)
        for(a,b),c in p.to_dict().items():out[int(b)]+=c*fmpq_poly([0,1])**int(a)
        return out
    def det(M):
        cache={};n=len(M);zero=fmpq_poly([]);one=fmpq_poly([1])
        def sub(rows,cols):
            if not rows:return one
            key=rows,cols
            if key not in cache:cache[key]=sum(((-1)**j*M[rows[0]][c]*sub(rows[1:],cols[:j]+cols[j+1:])for j,c in enumerate(cols)),zero)
            return cache[key]
        return sub(tuple(range(n)),tuple(range(n)))
    recipes=[]
    def actual_minor(label,M,rank):
        value=nmod_mat([[at(c)for c in row]for row in M],prime);assert value.rank()==rank,('generic D4 matrix rank',label,value.rank(),rank)
        rows=pivots(value.transpose());cols=pivots(nmod_mat([[value[i,j]for j in range(value.ncols())]for i in rows],prime));assert len(rows)==len(cols)==rank
        q=det([[M[i][j]for j in cols]for i in rows]);assert q and at(q);add(label,q,'new_pencil');recipes.append({'label':label,'rows':rows,'columns':cols,'polynomial':list(map(str,q.coeffs()))})
    for i,q in enumerate(pencil['source_quadric_scalings']):add('new_full_Q_content_'+str(i),dec(q['polynomial_content']),'new_pencil')
    for i,q in enumerate(pencil['positive_quadric_relations']):
        assert q['linear_row_content']=='1';add('new_positive_row_content_'+str(i),univ(q['linear_row_content'])[0],'new_pencil')
    factors=[univ(s)for s in minors['known_primitive_ratio_factors']];assert all(len(f)==2 for f in factors)
    for i,f in enumerate(factors):add('new_root_leading_'+str(i),f[1],'new_pencil')
    for i,f in enumerate(factors):
        for j,g in enumerate(factors[:i]):add('new_root_collision_'+str(i)+'_'+str(j),f[1]*g[0]-f[0]*g[1],'new_pencil')
    for i,q in enumerate(minors['records']):add('new_maximal_quotient_content_'+str(i),univ(q['parameter_content'])[0],'new_pencil')
    ia,ib,co=saved['cases'][0]['quotient_pair'];qa=univ(minors['records'][ia]['primitive_quotient']);qq=univ(minors['records'][ib]['primitive_quotient']);assert len(qa)<=3 and len(qq)<=3
    qa += [fmpq_poly([])]*(3-len(qa));qq += [fmpq_poly([])]*(3-len(qq));qb=[a+co*b for a,b in zip(qa,qq)]
    syl=[[qa[2],qa[1],qa[0],fmpq_poly([])],[fmpq_poly([]),qa[2],qa[1],qa[0]],[qb[2],qb[1],qb[0],fmpq_poly([])],[fmpq_poly([]),qb[2],qb[1],qb[0]]];S=det(syl);assert at(S);add('new_actual_quotient_Sylvester',S,'new_pencil')
    E=[[univ(s)for s in row]for row in pencil['new_matrix_E6x8']];E1=[[q[1]if len(q)>1 else fmpq_poly([])for q in row]for row in E];actual_minor('new_infinity_rank6',E1,6)
    for ri,r in enumerate(flags):
        F=[[dec(c)for c in row]for row in r['original_kernel_coefficients']];N,D=dec(r['u_numerator']),dec(r['u_denominator']);ER=[[D*q[0]+(N*q[1]if len(q)>1 else fmpq_poly([]))for q in row]for row in E]
        actual_minor('new_root_pencil_rank_'+str(ri),ER,8-r['kernel_dimension']);actual_minor('new_root_kernel_frame_'+str(ri),F,r['kernel_dimension'])
        add('new_root_original_marker_'+str(ri),F[1][0],'new_pencil')
        aligned=[[dec(c)for c in row]for row in r['marker_aligned_kernel']];add('new_root_aligned_marker_'+str(ri),aligned[1][0],'new_pencil')
        for j,c in enumerate(r['aligned_column_contents']):add('new_root_alignment_content_'+str(ri)+'_'+str(j),dec(c),'new_pencil')
        for j,q in enumerate(r['restricted_quadrics']):add('new_restricted_Q_content_'+str(ri)+'_'+str(j),dec(q['content']),'new_pencil')
        for j,q in enumerate(r['positive_marker_relations']):add('new_positive_marker_content_'+str(ri)+'_'+str(j),dec(q['linear_content']),'new_pencil')
        L=[[dec(c)for c in row]for row in r['new_linear_rows']];actual_minor('new_marker_linear_rank_'+str(ri),L,3 if ri==1 else 2)
        if ri!=1:
            rec=r['second_kernel_recipe'];add('new_second_kernel_minor_'+str(ri),dec(rec['minor']),'new_pencil')
            for j,c in enumerate(rec['column_contents']):add('new_second_kernel_content_'+str(ri)+'_'+str(j),dec(c),'new_pencil')
            second=[[dec(c)for c in row]for row in r['second_kernel']];add('new_final_marker_coefficient_'+str(ri),second[0][0],'new_pencil')
            if ri==2:actual_minor('new_final_marker_quotient_rank2',[[dec(c)for c in row]for row in r['final_marker_linear_quotients']],2)
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    # Homogeneous point maps allow one common projective B-clear per map.
    def images(texts,names,point):
        ctx=fmpq_mpoly_ctx.get(tuple(names)+('k','tau'));polys=[fmpq_mpoly(s,ctx)for s in texts];D=max((int(e[-1])for q in polys for e in q.to_dict()),default=0);C=math.lcm(*(int(c.denominator)for q in polys for c in q.coeffs()));out=[]
        for q in polys:
            result=Z
            for e,c in q.to_dict().items():
                assert sum(e[:-2])==1;j=next(j for j,a in enumerate(e[:-2])if a);result+=int(c*C)*X**int(e[-2])*A**int(e[-1])*B**(D-int(e[-1]))*point[j]
            out.append(result)
        return out
    # Do not clear rows separately:they form one projective point.
    rawpoint=list(map(dec,flags[0]['remaining_original_eight_point']));Cpoint=math.lcm(*(int(c.denominator)for q in rawpoint for c in q.coeffs()));point=[fmpz_poly([int(c*Cpoint)for c in q.coeffs()])for q in rawpoint]
    old8=images(geom['original_eight_images'],('m0','m1')+tuple('s'+str(i)for i in range(6)),point);old9=images(eight['images'],tuple('u'+str(i)for i in range(8)),old8)
    wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pf=fmpq_mpoly(model['border_Phi'][0],wc);D=max(int(e[-1])for e in pf.to_dict());C=math.lcm(*(int(c.denominator)for c in pf.coeffs()));value=Z;pc={}
    for e,c in pf.to_dict().items():
        term=int(c*C)*X**int(e[-2])*A**int(e[-1])*B**(D-int(e[-1]))
        for i,a in enumerate(e[:-2]):
            if a:
                key=i,int(a)
                if key not in pc:pc[key]=old9[i]**int(a)
                term*=pc[key]
        value+=term
    assert value and int(value(kval))%prime;add('new_first_root_actual_original_Pf0',value,'new_pencil')
    return text,Stexts,list(controls.values()),candidates,new,{'actual_minor_recipes':recipes,'quotient_pair':[ia,ib,co],'quotient_Sylvester':list(map(str,S.coeffs())),'first_root_original_Pf0':list(map(int,value.coeffs()))}


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_closed_controls';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped D4 control screen'
    def expired(a,b):raise TimeoutError('600-second D4 complete control screen')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    spec,data=sources(scratch/'raw');model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text());text,Stexts,controls,candidates,new,recipes=inventory(model)
    records=[];print('D4_COMPLETE_FIELDS',len(candidates),'pairs',sum(len(c)-1 for c in candidates),flush=True)
    for index,coeffs in enumerate(sorted(candidates,key=lambda c:(len(c),c))):
        g=fmpz_poly(list(coeffs));found=None;failed=[];attempts=0
        for p in primerange(1009,3000):
            if not int(g.leading_coefficient())%p:continue
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,p)%p for h,e in nmod_poly(g.coeffs(),p).factor()[1]if h.degree()==1)
            for k in roots:
                if not int(B(k))%p:continue
                tau=int(A(k))*pow(int(B(k)),-1,p)%p;pt=Point(k,tau,p)
                if not all(pt.scalar(s)for s in Stexts):continue
                M=matrix_at(data,k,tau,p,708);rank=M.rank();assert rank<=466;attempts+=1
                if rank==466:found={'prime':int(p),'k':k,'tau':tau,'source466_minor':minor_record(M,p)};break
                failed.append({'prime':int(p),'k':k,'tau':tau,'rank':rank})
                if attempts>=6:break
            if found or attempts>=6:break
        zeros=[q['label']for q in new if not fmpz_poly(q['polynomial'])%g]
        records.append({'field_polynomial':list(coeffs),'degree':g.degree(),'origins':candidates[coeffs],'zero_new_D4_controls':zeros,'witness':found,'failed_rank_samples':failed})
        print('D4_CLOSED_CONTROL_FIELD',index,'degree',g.degree(),'source466',bool(found),'new_flags_zero',len(zeros),'seconds',time.monotonic()-start,flush=True)
    pins=['certificates/first_I_D4_closed_exclusion.json.gz','certificates/first_I_graph_quartic_upper_bound_D4.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_tau24_all_closed_exclusion.json.gz','certificates/first_I_L2_all_closed_exclusion.json.gz','certificates/first_I_L21_all_closed_exclusion.json.gz']
    report={'status':'DISCOVERY_ONLY_COMPLETE_D4_A0_AND_NEW_PENCIL_CONTROLS','controls':controls,'new_D4_controls':new,'new_actual_recipes':recipes,'records':records,'field_count':len(records),'coefficient_pair_count':sum(r['degree']for r in records),'fresh_original_source_sha256':spec['fresh_source_sha256'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'seconds':time.monotonic()-start}
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
