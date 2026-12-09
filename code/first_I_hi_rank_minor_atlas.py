#!/usr/bin/env python3
"""Smaller uniform hi open from positive norm-minor rank atlases.

600s/2GiB,at most8 alternate minors and2 fixed linear combinations each
per rank condition;all old field and scalar-norm gates are unchanged.
Every gcd has a full positive Bezout identity.Rank conditions may choose
different minor witnesses;the frozen degree89 theorem is not modified.
"""
import itertools,json,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_nil_parent_primitive_basis import run as primitive,NonIntegralSample
from first_I_hi_quartic_coefficient_algebra import decode_field,Element
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_hi_native_quotient import encode_field


def compute():
    start=time.monotonic();pre,data=primitive();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,internal,pool,evalB,evalF,evalQ=data;old=archive('certificates/first_I_hi_uniform_Koszul_open.json.gz')['all_original_cycles_norms_and_poles'];zero,one=Q.zero,Q.one;total=lambda values:sum(values,zero);poly=lambda c:fmpq_poly([fmpq(x)for x in c]);rad=lambda p:p//p.gcd(p.derivative())if p.degree()>0 else fmpq_poly([1]);monic=lambda p:p/p.leading_coefficient();dec=lambda c:NativeQuadraticFraction(Q,Element(F,[decode_field(B,x)for x in c[0]]),Element(F,[decode_field(B,x)for x in c[1]]));vec=lambda v:[dec(c)for c in v]
    D0=fmpq_poly([1])
    def lcm(a,b):
        if not b or b.degree()<=0:return a
        b=monic(rad(b));return monic((a*b)//a.gcd(b))
    for den in old['all_regular_scalar_denominator_polynomials']:D0=lcm(D0,poly(den))
    t=fmpq_poly([0,1]);D0=lcm(D0,t*(t-2)*(t-4)*(t*t-10*t+32));closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz')['fresh_original_projective_resultant_and_native_Macaulay_matrices']['closed_discovery']['chart_V_resultant']['native'];a,b,d=[poly(closed[k])for k in['real','imag','den']];D0=lcm(D0,a*a+b*b);D0=lcm(D0,d)
    for rec in old['all15_actual_unit_norms'][:7]:D0=lcm(D0,poly(rec['Gaussian_QQ_numerator_coefficients']));D0=lcm(D0,poly(rec['quadratic_then_quartic_scalar_norm']['den']))
    assert D0.degree()==47;print('HI_RANK_ATLAS_FIXED_REGULARITY_DEGREE',D0.degree(),flush=True)
    def det(M):
        out=zero;n=len(M)
        for p in itertools.permutations(range(n)):
            v=one
            for i,j in enumerate(p):v*=M[i][j]
            out+=(-1 if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2 else 1)*v
        return out
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    matrices={}
    for name,v in[('up',up),('um',um)]:
        matrices[name+'_right_nil_rank3']=[[total(R[k][4*a+b]*v[b]for b in range(4))for a in range(4)]for k in range(6)];matrices[name+'_left_nil_rank3']=[[total(R[k][4*b+a]*v[b]for b in range(4))for a in range(4)]for k in range(6)]
    pr=old['exact_original_E2_cycles']['plane_cycle']['records']
    for name,i in[('up',0),('um',1)]:
        ann=internal[i][0]
        for tag,key in[('canonical','canonical_plane_generator'),('second','second_plane_generator')]:matrices[name+'_'+tag+'_colon_rank2']=colmatrix(ann,vec(pr[i][key]))
    unitmap={r['label']:r for r in old['all15_actual_unit_norms']};selections={r['label']:r for r in old['original_rank_minor_selections']};records=[];D=D0
    def scalarpoly(p):
        raw=p.to_dict();return fmpq_poly([raw.get((j,),0)for j in range(max((int(m[0])for m in raw),default=-1)+1)])
    def norm_record(value):
        n=F.norm(value.norm())
        if not n:return None
        a,b,d=[scalarpoly(p)for p in[n.real,n.imag,n.den]];num=a*a+b*b;assert num.degree()<=3200;den=d*d;g=num.gcd(den);num=num//g;den=den//g
        assert not D0%monic(rad(den)),'a new norm acquired a pole outside regular coordinates'
        return {'scalar_norm':encode_field(n),'actual_QQ_norm_numerator':list(map(str,num.coeffs())),'actual_QQ_norm_denominator':list(map(str,den.coeffs()))},monic(rad(num))
    for label,M in matrices.items():
        rank=3 if 'rank3'in label else 2;sel=selections[label];rows,cols=sel['rows'],sel['columns'];g0=det([[M[i][j]for j in cols]for i in rows]);assert g0==dec(unitmap[label]['actual_field_unit']);n0,q0=norm_record(g0);G=q0;weights=[fmpq_poly([1])];witnesses=[{'kind':'original_minor','rows':rows,'columns':cols,'norm':n0,'squarefree_numerator':list(map(str,q0.coeffs()))}];extra=G//G.gcd(D0);candidates=0;point=None
        if extra.degree()>0:
            for sample in pool:
                try:mod=[[evalQ(c,sample)for c in row]for row in M]
                except NonIntegralSample:continue
                if nmod_mat(mod,sample['p']).rank()==rank:point=sample;break
            assert point;p=point['p']
            positions=[(rr,cc)for rr in reversed(list(itertools.combinations(range(len(M)),rank)))for cc in reversed(list(itertools.combinations(range(len(M[0])),rank)))]
            for rr,cc in positions:
                if tuple(rows)==rr and tuple(cols)==cc:continue
                if not nmod_mat([[mod[i][j]for j in cc]for i in rr],p).det():continue
                g1=det([[M[i][j]for j in cc]for i in rr]);assert g1;candidates+=1
                for coefficient in[1,2]:
                    value=g0+coefficient*g1
                    if not value:continue
                    result=norm_record(value)
                    if result is None:continue
                    norm,q=result;newG,s,u=G.xgcd(q);lc=newG.leading_coefficient();newG/=lc;s/=lc;u/=lc;weights=[s*w for w in weights]+[u];witnesses.append({'kind':'positive_two_minor_combination','alternate_rows':rr,'alternate_columns':cc,'coefficient':coefficient,'norm':norm,'squarefree_numerator':list(map(str,q.coeffs()))});assert sum((w*poly(v['squarefree_numerator'])for w,v in zip(weights,witnesses)),fmpq_poly([]))==newG;G=newG;extra=G//G.gcd(D0);print('HI_RANK_ATLAS_GCD',label,'witnesses',len(witnesses),'extra_degree',extra.degree(),'seconds',time.monotonic()-start,flush=True)
                    if extra.degree()==0:break
                if extra.degree()==0 or candidates==8:break
        D=lcm(D,G);records.append({'rank_condition':label,'matrix_shape':[len(M),len(M[0])],'rank':rank,'witnesses':witnesses,'all_positive_Bezout_weights':[[str(c)for c in w.coeffs()]for w in weights],'exact_squarefree_norm_gcd':list(map(str,G.coeffs())),'extra_degree_outside_fixed_regularity':extra.degree(),'alternate_minors_tried':candidates});(ROOT/'work/first_I_hi_rank_atlas_prefix.json').write_text(json.dumps({'status':'POSITIVE_PREFIX_ONLY','completed_rank_atlases':records,'current_D':list(map(str,D.coeffs()))},indent=2)+'\n');print('HI_RANK_ATLAS_CONDITION_COMPLETE',label,'currentDdegree',D.degree(),flush=True)
    oldD=poly(old['squarefree_QQ_exclusion_polynomial']);assert not oldD%D;assert D.gcd(D.derivative()).degree()==0;scalar,factors=D.factor();assert all(e==1 for f,e in factors)
    report={'status':'HI_POSITIVE_NORM_MINOR_RANK_ATLAS_SMALLER_UNIFORM_AS_OPEN','fixed_regularity_and_hyperplane_polynomial':list(map(str,D0.coeffs())),'fixed_regularity_degree':D0.degree(),'all_eight_original_rank_atlases':records,'squarefree_QQ_exclusion_polynomial':list(map(str,D.coeffs())),'exclusion_degree':D.degree(),'squarefree_factors':[[str(c)for c in f.coeffs()]for f,e in factors],'allowed_exception_upper_bound':D.degree()-3,'old89_polynomial_divides_by_new_D_exact':True,'limits':['The source identities and all-degree Frobenius lemma are inherited exactly from the frozen degree89 theorem.','Every newrankwitness is an explicit linear combination of actual minors;no upperrank is inferred from finite ranks.','Excludedvalues are not assertedNONAS;originalcandidate exhaustion/fullAS4remainOPEN.']}
    signal.alarm(0);print(report['status'],'Ddegree',D.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_rank_minor_atlas.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
