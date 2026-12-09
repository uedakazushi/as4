#!/usr/bin/env python3
"""Fresh small-field positive certificates close the entire tau24 line.

No native Groebner calculation is needed in this replay: reconstruct
all21 number-field coefficients,kernels,affine charts and actual Q/P,
then multiply every stored positive identity on every monomial.
"""
import argparse,hashlib,json,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_pencil_boundary_field import Field,fresh_quotients
from first_I_tau24_small_closed_pencils import Polys,trim,divrem,gcd,rref_kernel
from fixed_certificate_archive import write_new_archive

DISC='research_inputs/first_I_tau24_small_closed_positive_discovery.json.gz'
CERT='certificates/first_I_tau24_all_closed_exclusion.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second tau24 all-closed replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    frozen=archive(DISC)
    for path,digest in frozen['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    closed=archive('certificates/first_I_tau24_closed_A0_and_regular_fields.json.gz')
    pfdisc=archive('research_inputs/first_I_tau24_collision_original_Pf_discovery.json.gz')
    for path,digest in pfdisc['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest
    scratch=ROOT/'work/first_I_tau24_all_closed_exclusion_verify';scratch.mkdir(exist_ok=True)
    spec=prepare(scratch/'raw');assert spec['fresh_source_sha256']==pfdisc['fresh_original_source_sha256']
    model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text())
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    geom,tab,fresh=fresh_quotients();assert fresh==frozen['fresh_old_quotient_identities']
    names8=('m0','m1')+tuple('s'+str(i)for i in range(6))
    oldf=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']
    reports=[];identity_count=0;marker_count=0
    for r,saved in zip(closed['remaining_fields'],frozen['records']):
        assert r['field_index']==saved['field_index']and r['field_polynomial']==saved['field_polynomial']
        F=Field(dict(r,tau_numerator=[24],tau_denominator=[1]));index=r['field_index'];isD4=saved['pencil']=='D4_new';assert isD4==(index==13)
        def dec(q):return fmpq_poly(list(map(fmpq,q)))%F.G
        def univ(text):
            q=fmpq_mpoly(text,F.qc);degree=max(0,int(q.degrees()[1]))
            return trim(F.homogeneous(text,degree))
        def add(a,b):
            return trim([(a[i]if i<len(a)else F.zero)+(b[i]if i<len(b)else F.zero)for i in range(max(len(a),len(b)))])
        def scale(a,c):return trim([F.mul(v,c)for v in a])
        def mul(a,b):
            out=[F.zero]*max(0,len(a)+len(b)-1)
            for i,c in enumerate(a):
                for j,d in enumerate(b):out[i+j]=(out[i+j]+F.mul(c,d))%F.G
            return trim(out)
        positive_D4=None
        if isD4:
            d4=archive('certificates/first_I_D4_closed_exclusion.json.gz')['certificate'];pencil=d4['positive_pencil'];minor=d4['pencil_minors']
            Etexts=pencil['new_matrix_E6x8'];factor_texts=minor['known_primitive_ratio_factors'];qtexts=[q['quotient']for q in minor['records']]
            E=[[univ(s)for s in row]for row in Etexts]
            A=fmpq_poly([1,2,-6,2,1]);B=fmpq_poly([0,1,0,1]);assert not(A-24*B)%F.G and B%F.G
            P8=Polys(F,8);variables=[{tuple(int(i==j)for i in range(8)):F.one}for j in range(8)];primitives=[]
            for text,scaling,frozenq in zip(geom['adapted_quadrics'],pencil['source_quadric_scalings'],pencil['primitive_full_quadrics']):
                raw=P8.text(text,names8,variables);q={tuple(m):dec(c)for m,c in frozenq if dec(c)};content=dec(scaling['polynomial_content']);assert content
                assert P8.scale(raw,F.power(B%F.G,scaling['tau_B_power']))==P8.scale(q,content)
                primitives.append(q)
            for row,proof in zip(E[:5],pencil['positive_quadric_relations']):
                assert proof['linear_row_content']=='1';lhs={}
                for w,q in zip(proof['weights'],primitives):lhs=P8.add(lhs,P8.scale(q,dec(w)))
                rhs={}
                for j,a in enumerate(row):
                    for power,c in enumerate(a):
                        assert power<=1
                        e=[0]*8;e[j]+=1;e[0 if power else 1]+=1
                        rhs=P8.add(rhs,{tuple(e):c}if c else{})
                assert lhs==rhs,'fresh all-coefficient positive D4 homogeneous pencil relation'
            # All28 actual D4 maximal minors,including13 missing markers.
            cache={}
            def det(rows,cols):
                key=rows,cols
                if key in cache:return cache[key]
                if not rows:return[F.one]
                ans=[]
                for h,j in enumerate(cols):ans=add(ans,scale(mul(E[rows[0]][j],det(rows[1:],cols[:h]+cols[h+1:])),(-1)**h*F.one))
                cache[key]=ans;return ans
            import itertools
            product=univ(minor['known_ratio_product']);bycols={tuple(q['columns']):q for q in minor['records']}
            total_scale=1
            for a in minor['row_integer_scales']:total_scale*=a
            for cols in itertools.combinations(range(8),6):
                d=scale(det(tuple(range(6)),cols),total_scale*F.one)
                if 0 not in cols or 1 not in cols:assert not d
                else:assert d==mul(product,univ(bycols[cols]['quotient']))
            positive_D4={'all15_source_scalings_exact_units':True,'all5_positive_homogeneous_relations_exact':True,'all28_actual_maximal_minors_exact':True}
        else:
            Etexts=geom['matrix_E6x8'];factor_texts=oldf;qtexts=[q['raw_integer_quotient']for q in tab['records']];E=[[univ(s)for s in row]for row in Etexts]
        factors=[univ(s)for s in factor_texts];roots=[]
        def addroot(N,D,label):
            assert N or D
            N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
            old=next((q for q in roots if q['N']==N and q['D']==D),None)
            if old:old['origins'].append(label)
            else:roots.append({'N':N,'D':D,'origins':[label]})
        for i,f in enumerate(factors):assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(i))
        gg=[]
        for s in qtexts:gg=gcd(gg,univ(s),F)
        assert gg and [F.encode(c)for c in gg]==saved['exact_quotient_gcd']
        extra=gg[:]
        for root in roots:
            if not root['D']:continue
            while len(extra)>1:
                q,rem=divrem(extra,[-root['N'],F.one],F)
                if rem:break
                extra=q
        assert len(extra)<=2 and [F.encode(c)for c in extra]==saved['remaining_extra_factor']
        if len(extra)==2:addroot(-extra[0],extra[1],'extra_maximal_minor_gcd')
        addroot(F.one,F.zero,'infinity');assert len(roots)==len(saved['roots'])
        root_reports=[]
        for root,rr in zip(roots,saved['roots']):
            N,D=root['N'],root['D'];assert F.encode(N)==rr['N']and F.encode(D)==rr['D']and root['origins']==rr['origins']
            Er=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E]
            frame,piv,free=rref_kernel(Er,F);assert piv==rr['pencil_pivot_columns']and free==rr['free_columns']
            assert [[F.encode(c)for c in row]for row in frame]==rr['kernel'];n=len(free);marker=1 if D else 0;mp=next((j for j,c in enumerate(frame[marker])if c),None)
            if mp is None:
                assert rr['status']=='EXACT_KERNEL_FORCES_REQUIRED_MARKER_ZERO';marker_count+=1
                root_reports.append({'origins':root['origins'],'status':rr['status'],'kernel_dimension':n});continue
            assert rr['status']in['EXACT_AFFINE_UNIT_IDENTITY','NO_UNIT_CERTIFICATE_WITHIN_DEGREE8']and mp==rr['marker_pivot']and marker==rr['marker_index']
            other=[j for j in range(n)if j!=mp];nv=len(other)+1;assert nv==rr['variables'];P=Polys(F,nv);images=[];iv=F.inv(frame[marker][mp])
            for i in range(8):
                const=F.mul(frame[i][mp],iv);q=P.scalar(const)
                for h,j in enumerate(other):
                    c=(frame[i][j]-F.mul(const,frame[marker][j]))%F.G
                    if c:q[tuple(int(a==h)for a in range(nv))]=c
                images.append(q)
            assert images[marker]==P.scalar(F.one)and (D or not images[1])
            assert [P.encode(q)for q in images]==rr['affine_images']
            Q=[P.text(s,names8,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names8,images)
            zz={tuple(int(a==nv-1)for a in range(nv)):F.one};I=[q for q in Q if q]+[P.add(P.mul(PP,zz),P.scalar(-F.one))]
            original_Pf=[]
            if rr['status']=='NO_UNIT_CERTIFICATE_WITHIN_DEGREE8':
                extension=next(q for q in pfdisc['records']if q['field_index']==index and q['root_index']==saved['roots'].index(rr))
                old8=[P.text(s,names8,images)for s in geom['original_eight_images']]
                old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8)for s in eight['images']]
                assert [P.encode(q)for q in old9]==extension['affine_original_nine_images']
                original_Pf=extension['original_border_Pf_indices'];assert original_Pf==list(range(15))
                for j in original_Pf:
                    q=P.text(model['border_Phi'][j],tuple('w'+str(i)for i in range(9)),old9)
                    if q:I.append(q)
                lift=extension['lift']
            else:lift=rr['lift']
            assert lift['status']=='EXACT_AFFINE_UNIT_IDENTITY'and [P.encode(q)for q in I]==lift['inputs']
            W=[{tuple(m):dec(c)for m,c in q}for q in lift['weights']];assert len(W)==len(I)
            total={}
            for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
            assert total==P.scalar(F.one),'independent exact number-field positive unit identity'
            identity_count+=1;root_reports.append({'origins':root['origins'],'status':'ALL_COEFFICIENT_POSITIVE_UNIT_IDENTITY','kernel_dimension':n,'variables':nv,'weight_terms':sum(map(len,W)),'original_border_Pf_indices':original_Pf})
        reports.append({'field_index':index,'degree':r['degree'],'field_polynomial':r['field_polynomial'],'pencil':saved['pencil'],
            'quotient_gcd':[F.encode(c)for c in gg],'complete_finite_critical_ratio_coverage':True,'infinity_included':True,'D4_fresh_positive_pencil':positive_D4,'root_exclusions':root_reports})
        print('PASS_TAU24_ALL_CLOSED_SMALL_FIELD',index,'degree',r['degree'],'roots',len(roots),'seconds',time.monotonic()-start,flush=True)
    assert len(reports)==len(frozen['records'])==6 and sum(r['degree']for r in reports)==21
    pins=[DISC,'research_inputs/first_I_tau24_collision_original_Pf_discovery.json.gz','certificates/first_I_tau24_closed_A0_and_regular_fields.json.gz','certificates/first_I_reflected_curve_exclusion.json','certificates/first_I_D4_closed_exclusion.json.gz']
    result={'status':'TAU24_ALL_S21_P_UNIT_CLOSED_COEFFICIENT_CANDIDATES_NON_AS','small_field_count':6,'small_coefficient_pair_count':21,
        'exact_affine_positive_unit_identities':identity_count,'exact_marker_zero_kernels':marker_count,'records':reports,
        'fresh_original_pencil_quotient_identities':fresh,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
            'The preceding closed-A0 theorem and complete denominator inventory leave only these six irreducible coefficient fields. Their degrees total21;all field arithmetic is exact modulo the original irreducible polynomial.',
            'For the original pencil,all15 quotient identities and all missing-marker maximal minors are freshly checked before specialization. On D4,a new positive pencil is checked by all15 actual source scalings,all5 homogeneous positive relations,and all28 actual maximal minors over the coefficient field.',
            'The exact gcd of all actual quotient polynomials is stripped only by the three known linear roots. Its remaining factor has degree at most1,so all critical finite ratios over the algebraic closure are listed. Infinity is checked separately. Other ratios have rank6 and the missing-marker minor identities force both markers zero.',
            'At every critical projective ratio,the exact RREF kernel is reconstructed. Either it forces the required nonzero marker to vanish,or that marker is normalized to1 and a full affine kernel chart is used.',
            'Every actual adapted Q and P is freshly restricted to the affine chart. At the two merged collision roots,the fifteen actual original border Pfaffians are also freshly pulled back through both coordinate maps. The stored positive weights satisfy a linear combination of these actual sources and P*z-1 equal to1 on every number-field coefficient and monomial. Thus no original-source-zero point in that chart can have P nonzero,over any algebraic extension or embedding. No finite-field zero inference or completeness of a truncated Groebner basis is used.',
            'The both-marker-zero branch is the already excluded fixedG6 branch. Combining all ratio charts excludes all21 remaining pairs,and hence every S21/P-unit coefficient on the tau24 line. Both roots and Nakayama signs are inherited from the original construction.'],
        'limits':['All-closed exclusion is on the selected first-form rank2 chart and tau24 line only.','Other finite-support points,other charts,AS sufficiency,all isomorphisms and fullAS4 remain open.','The21 pairs are not added to the older39/7906 census without a separate disjointness check.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'positive identities',identity_count,'markerzero',marker_count,'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'tau24 all-closed fresh replay mismatch'
