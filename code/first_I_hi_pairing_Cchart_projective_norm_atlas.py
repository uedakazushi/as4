#!/usr/bin/env python3
"""Intrinsic source-matrix rank atlas removing quotient-basis poles.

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
from primitive_quartic_norm import norm as primitive_norm,scalar_bound
from first_I_hi_pairing_entry_normalization import compute as pairing_chart
from first_I_hi_second_plane_C_chart import compute as second_chart


def compute():
    start=time.monotonic();pre,data=primitive();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,internal,pool,evalB,evalF,evalQ=data;old=archive('certificates/first_I_hi_uniform_Koszul_open.json.gz')['all_original_cycles_norms_and_poles'];zero,one=Q.zero,Q.one;total=lambda values:sum(values,zero);poly=lambda c:fmpq_poly([fmpq(x)for x in c]);rad=lambda p:p//p.gcd(p.derivative())if p.degree()>0 else fmpq_poly([1]);monic=lambda p:p/p.leading_coefficient();dec=lambda c:NativeQuadraticFraction(Q,Element(F,[decode_field(B,x)for x in c[0]]),Element(F,[decode_field(B,x)for x in c[1]]));vec=lambda v:[dec(c)for c in v]
    D0=fmpq_poly([1]);pole_sources=set()
    def lcm(a,b):
        if not b or b.degree()<=0:return a
        b=monic(rad(b));return monic((a*b)//a.gcd(b))
    def add_den(c):
        nonlocal D0
        p=poly(c);D0=lcm(D0,p);pole_sources.add(tuple(map(str,p.coeffs())))
    def regular(value):
        if isinstance(value,dict):
            if all(k in value for k in['real','imag','den']):add_den(value['den'])
            else:
                for x in value.values():regular(x)
        elif isinstance(value,(list,tuple)):
            for x in value:regular(x)
        elif hasattr(value,'real')and hasattr(value,'imag')and hasattr(value,'den'):
            raw=value.den.to_dict();add_den([str(raw.get((j,),0))for j in range(max((int(m[0])for m in raw),default=-1)+1)])
        elif isinstance(value,Element):regular(value.values)
        elif isinstance(value,NativeQuadraticFraction):regular(value.a);regular(value.b)
    pairing=pairing_chart();second=second_chart();signal.alarm(max(1,int(600-(time.monotonic()-start))));cycles=old['exact_original_E2_cycles'];pr=cycles['plane_cycle']['records'];regular([R,W,F.table]);regular(archive('certificates/first_I_hi_native_quartic_generic_AS.json.gz'))
    for record in pr:regular(record['canonical_plane_generator'])
    regular([second['plus_generator'],second['minus_generator'],pairing['plus_q'],pairing['minus_q'],pairing['pairing_matrices']])
    t=fmpq_poly([0,1]);D0=lcm(D0,t*(t-2)*(t-4)*(t*t-10*t+32));closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz')['fresh_original_projective_resultant_and_native_Macaulay_matrices']['closed_discovery']['chart_V_resultant']['native'];a,b,d=[poly(closed[k])for k in['real','imag','den']];D0=lcm(D0,a*a+b*b);D0=lcm(D0,d)
    for rec in pairing['determinant_norms']:
        for key in['QQ_numerator_factors','QQ_denominator_factors']:
            for q in rec[key]:D0=lcm(D0,poly(q))
    print('HI_PAIRING_CCHART_FIXED_REGULARITY_DEGREE',D0.degree(),flush=True)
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
        matrices[name+'_right_nil_rank3']=[[total(R[k][4*a+b]*v[b]for b in range(4))for a in[0,2,3]]for k in range(6)];matrices[name+'_left_nil_rank3']=[[total(R[k][4*b+a]*v[b]for b in range(4))for a in[0,2,3]]for k in range(6)]
    eu,au=vec(pr[0]['canonical_plane_generator']),vec(second['plus_generator']);em,am=vec(pr[1]['canonical_plane_generator']),vec(second['minus_generator'])
    generic_memberships=[]
    for name,i,v,x,target in[('up_canonical',0,up,eu,[up,au]),('up_second',0,up,au,[um,em]),('um_canonical',1,um,em,[um,am]),('um_second',1,um,am,[up,eu])]:
        ann=internal[i][0];N=colmatrix(ann,x);assert all(not total(row[a]*g[a]for a in range(4))for row in N for g in target)
        # This proves generic membership and every4minor upper identity of
        # [mu_v | mu_x(target)].The augmented source entries are regular
        # without the quotient-annihilator basis poles,so all zero minors
        # specialize across those poles in the finitefree coefficient order.
        generic_memberships.append({'plane':name,'all_original_generic_target_memberships_exact':True,'closed_extension':'All4minors of the regular augmented source matrix vanish;rank3ofmu_v then givesclosedmembership.'})
        right=matrices[('up'if i==0 else'um')+'_right_nil_rank3'];extra=[[total(R[k][4*a+b]*x[b]for b in range(4))for a in range(4)]for k in range(6)];matrices[name+'_ideal_rank5']=[r+e for r,e in zip(right,extra)]
    projective_scalings={}
    for label,oldgen,newgen in [('up_second_ideal_rank5',vec(pr[0]['second_plane_generator']),au),('um_second_ideal_rank5',vec(pr[1]['second_plane_generator']),am)]:
        scale=oldgen[2];assert scale and all(x*scale==y for x,y in zip(newgen,oldgen));actual=matrices[label];right=[row[:3]for row in actual];extra=[[total(R[k][4*a+b]*oldgen[b]for b in range(4))for a in range(4)]for k in range(6)];oldmatrix=[r+e for r,e in zip(right,extra)];assert all(actual[i][j]*scale==oldmatrix[i][j]for i in range(6)for j in range(3,7));scale_norm,scale_replay=primitive_norm(F,scale);assert scale_norm;projective_scalings[label]=(scale_norm,scale_replay);matrices[label]=oldmatrix
    records=[];D=D0
    def scalarpoly(p):
        raw=p.to_dict();return fmpq_poly([raw.get((j,),0)for j in range(max((int(m[0])for m in raw),default=-1)+1)])
    def norm_record(value):
        n,primitive_replay=primitive_norm(F,value)
        if label in projective_scalings:
            scale_norm,scale_replay=projective_scalings[label];n=scalar_bound(scalar_bound(n/scale_norm)/scale_norm);primitive_replay={'unscaled_old_chart_norm':primitive_replay,'projective_scale_norm':encode_field(scale_norm),'scale_norm_replay':scale_replay,'actual_column_scalings_exact':True,'identity':'Each5minor contains exactly2rescaledcolumns,soN(actual_Cchart_minor)=N(old_minor)/N(scale)^2.'}
        if not n:return None
        a,b,d=[scalarpoly(p)for p in[n.real,n.imag,n.den]];num=a*a+b*b;assert num.degree()<=3200;den=d*d;g=num.gcd(den);num=num//g;den=den//g
        assert not D0%monic(rad(den)),'a new norm acquired a pole outside regular coordinates'
        return {'norm_primitive_replay':primitive_replay,'scalar_norm':encode_field(n),'actual_QQ_norm_numerator':list(map(str,num.coeffs())),'actual_QQ_norm_denominator':list(map(str,den.coeffs()))},monic(rad(num))
    for label,M in matrices.items():
        rank=3 if 'rank3'in label else 5;point=None
        for sample in pool:
            try:mod=[[evalQ(c,sample)for c in row]for row in M]
            except NonIntegralSample:continue
            if nmod_mat(mod,sample['p']).rank()==rank:point=sample;break
        assert point;p=point['p']
        columnsets=[tuple(range(3))]if rank==3 else[tuple(range(3))+tuple(3+j for j in pair)for pair in itertools.combinations(range(4),2)]
        positions=[(rr,cc)for rr in reversed(list(itertools.combinations(range(len(M)),rank)))for cc in reversed(columnsets)if nmod_mat([[mod[i][j]for j in cc]for i in rr],p).det()]
        assert positions;rows,cols=positions[0];g0=det([[M[i][j]for j in cols]for i in rows]);assert g0;n0,q0=norm_record(g0);G=q0;weights=[fmpq_poly([1])];witnesses=[{'kind':'original_minor','rows':rows,'columns':cols,'norm':n0,'squarefree_numerator':list(map(str,q0.coeffs()))}];extra=G//G.gcd(D0);candidates=0
        if extra.degree()>0:
            for rr,cc in positions[1:]:
                g1=det([[M[i][j]for j in cc]for i in rr]);assert g1;candidates+=1
                for coefficient in[1,2]:
                    value=g0+coefficient*g1
                    if not value:continue
                    result=norm_record(value)
                    if result is None:continue
                    norm,q=result;newG,s,u=G.xgcd(q);lc=newG.leading_coefficient();newG/=lc;s/=lc;u/=lc;weights=[s*w for w in weights]+[u];witnesses.append({'kind':'positive_two_minor_combination','alternate_rows':rr,'alternate_columns':cc,'coefficient':coefficient,'norm':norm,'squarefree_numerator':list(map(str,q.coeffs()))});assert sum((w*poly(v['squarefree_numerator'])for w,v in zip(weights,witnesses)),fmpq_poly([]))==newG;G=newG;extra=G//G.gcd(D0);print('HI_RANK_ATLAS_GCD',label,'witnesses',len(witnesses),'extra_degree',extra.degree(),'seconds',time.monotonic()-start,flush=True)
                    if extra.degree()==0:break
                if extra.degree()==0 or candidates==8:break
        D=lcm(D,G);records.append({'rank_condition':label,'matrix_shape':[len(M),len(M[0])],'rank':rank,'witnesses':witnesses,'all_positive_Bezout_weights':[[str(c)for c in w.coeffs()]for w in weights],'exact_squarefree_norm_gcd':list(map(str,G.coeffs())),'extra_degree_outside_fixed_regularity':extra.degree(),'alternate_minors_tried':candidates});(ROOT/'work/first_I_hi_pairing_Cchart_projective_norm_atlas_prefix.json').write_text(json.dumps({'status':'POSITIVE_PREFIX_ONLY','completed_rank_atlases':records,'current_D':list(map(str,D.coeffs()))},indent=2)+'\n');print('HI_RANK_ATLAS_CONDITION_COMPLETE',label,'currentDdegree',D.degree(),flush=True)
    rawD=D;oldD=poly(archive('certificates/first_I_hi_intrinsic_rank_Koszul_open.json.gz')['fresh_original_source_rank_atlas']['squarefree_QQ_exclusion_polynomial']);D,bez_old,bez_raw=oldD.xgcd(rawD);assert bez_old*oldD+bez_raw*rawD==D;assert D.gcd(D.derivative()).degree()==0;scalar,factors=D.factor();assert all(e==1 for f,e in factors)
    report={'status':'HI_PAIRING_CCHART_PROJECTIVE_NORM_ATLAS_NEW_LOCALIZATION','new_pairing_chart':pairing,'new_second_plane_chart':second,'fixed_regularity_and_hyperplane_polynomial':list(map(str,D0.coeffs())),'fixed_regularity_degree':D0.degree(),'regular_scalar_denominators_without_quotient_basis':[list(x)for x in sorted(pole_sources)],'generic_memberships_and_closed_rank_upper_extension':generic_memberships,'raw_new_localization_polynomial':list(map(str,rawD.coeffs())),'positive_old_new_open_Bezout_weights':[[str(c)for c in q.coeffs()]for q in[bez_old,bez_raw]],'all_eight_original_rank_atlases':records,'squarefree_QQ_exclusion_polynomial':list(map(str,D.coeffs())),'exclusion_degree':D.degree(),'squarefree_factors':[[str(c)for c in f.coeffs()]for f,e in factors],'allowed_exception_upper_bound':D.degree()-3,'old23_polynomial_divides_by_new_D_exact':True,'limits':['The generic zero minors extend across quotient-basis poles because the actual source entries remain regular in the finitefree coefficient order.The all-degree scalarFrobeniuslemma is inherited from the frozen degree89 theorem.','Every newrankwitness is an explicit linear combination of actual minors;no upperrank is inferred from finite ranks.','Excludedvalues are not assertedNONAS;originalcandidate exhaustion/fullAS4remainOPEN.']}
    signal.alarm(0);print(report['status'],'Ddegree',D.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_pairing_Cchart_projective_norm_atlas.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
