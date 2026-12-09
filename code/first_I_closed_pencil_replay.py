"""Fresh projective pencil and positive-source identities in a number field."""
import itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_L2_small_closed_pencils import NumberFieldPolys
from first_I_tau24_small_closed_pencils import trim,gcd,divrem,rref_kernel


def replay_case(saved,F,geom,tab,model,eight):
    names=('m0','m1')+tuple('s'+str(i)for i in range(6));isD4=saved['pencil']=='D4_new'
    def dec(c):return fmpq_poly(list(map(fmpq,c)))%F.G
    def univ(text):
        p=fmpq_mpoly(text,F.qc);D=max(0,int(p.degrees()[1]));iv=F.inv(F.power(F.B,D));return trim([F.mul(c,iv)for c in F.homogeneous(text,D)])
    def add(a,b):return trim([(a[i]if i<len(a)else F.zero)+(b[i]if i<len(b)else F.zero)for i in range(max(len(a),len(b)))])
    def scale(a,c):return trim([F.mul(v,c)for v in a])
    def mul(a,b):
        out=[F.zero]*max(0,len(a)+len(b)-1)
        for i,c in enumerate(a):
            for j,d in enumerate(b):out[i+j]=(out[i+j]+F.mul(c,d))%F.G
        return trim(out)
    if isD4:
        d4=archive('certificates/first_I_D4_closed_exclusion.json.gz')['certificate'];pencil=d4['positive_pencil'];minor=d4['pencil_minors'];Etexts=pencil['new_matrix_E6x8'];factor_texts=minor['known_primitive_ratio_factors'];qtexts=[q['quotient']for q in minor['records']]
        E=[[univ(s)for s in row]for row in Etexts];AG=fmpq_poly([1,2,-6,2,1]);BG=fmpq_poly([0,1,0,1]);assert not(F.mul(AG%F.G,F.B)-F.mul(F.A,BG%F.G))%F.G and BG%F.G
        P8=NumberFieldPolys(F,8);variables=[{tuple(int(a==i)for a in range(8)):F.one}for i in range(8)];primitives=[]
        for text,scaling,frozen in zip(geom['adapted_quadrics'],pencil['source_quadric_scalings'],pencil['primitive_full_quadrics']):
            raw=P8.text(text,names,variables);q={tuple(m):dec(c)for m,c in frozen if dec(c)};content=dec(scaling['polynomial_content']);assert content
            assert P8.scale(raw,F.power(BG%F.G,scaling['tau_B_power']))==P8.scale(q,content);primitives.append(q)
        for row,proof in zip(E[:5],pencil['positive_quadric_relations']):
            assert proof['linear_row_content']=='1';lhs={};rhs={}
            for w,q in zip(proof['weights'],primitives):lhs=P8.add(lhs,P8.scale(q,dec(w)))
            for j,a in enumerate(row):
                for h,c in enumerate(a):
                    assert h<=1;e=[0]*8;e[j]+=1;e[0 if h else 1]+=1
                    if c:rhs=P8.add(rhs,{tuple(e):c})
            assert lhs==rhs,'positive homogeneous D4 relation'
        cache={}
        def det(rows,cols):
            if not rows:return[F.one]
            key=rows,cols
            if key not in cache:
                ans=[]
                for i,j in enumerate(cols):ans=add(ans,scale(mul(E[rows[0]][j],det(rows[1:],cols[:i]+cols[i+1:])),(-1)**i*F.one))
                cache[key]=ans
            return cache[key]
        overall=1
        for c in minor['row_integer_scales']:overall*=c
        product=univ(minor['known_ratio_product']);bycols={tuple(q['columns']):q for q in minor['records']}
        for cols in itertools.combinations(range(8),6):
            d=scale(det(tuple(range(6)),cols),overall*F.one)
            if 0 not in cols or 1 not in cols:assert not d
            else:assert d==mul(product,univ(bycols[cols]['quotient']))
    else:
        Etexts=geom['matrix_E6x8'];factor_texts=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2'];qtexts=[q['raw_integer_quotient']for q in tab['records']];E=[[univ(s)for s in row]for row in Etexts]
    roots=[]
    def addroot(N,D,label):
        assert N or D
        N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
        old=next((q for q in roots if q['N']==N and q['D']==D),None)
        if old:old['origins'].append(label)
        else:roots.append({'N':N,'D':D,'origins':[label]})
    for i,s in enumerate(factor_texts):f=univ(s);assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(i))
    gg=[]
    for s in qtexts:gg=gcd(gg,univ(s),F)
    assert gg and[F.encode(c)for c in gg]==saved['quotient_gcd'];extra=gg[:]
    for root in roots:
        if not root['D']:continue
        while len(extra)>1:
            q,r=divrem(extra,[-root['N'],F.one],F)
            if r:break
            extra=q
    assert len(extra)<=2 and[F.encode(c)for c in extra]==saved['extra_factor']
    if len(extra)==2:addroot(-extra[0],extra[1],'extra_maximal_minor_gcd')
    addroot(F.one,F.zero,'infinity');assert len(roots)==len(saved['roots']);result=[]
    for root,rr in zip(roots,saved['roots']):
        N,D=root['N'],root['D'];assert F.encode(N)==rr['N']and F.encode(D)==rr['D']and root['origins']==rr['origins']
        Er=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E];frame,piv,free=rref_kernel(Er,F);assert piv==rr['pivot_columns']and free==rr['free_columns']and[[F.encode(c)for c in row]for row in frame]==rr['kernel']
        n=len(free);marker=1 if D else 0;mp=next((j for j,c in enumerate(frame[marker])if c),None)
        if mp is None:assert rr['status']=='EXACT_KERNEL_FORCES_REQUIRED_MARKER_ZERO';result.append({'origins':root['origins'],'kernel_dimension':n,'marker_forced_zero':True});continue
        assert rr['status']=='EXACT_AFFINE_UNIT_IDENTITY'and mp==rr['marker_pivot']and marker==rr['marker_index']and n==rr['variables']
        P=NumberFieldPolys(F,n);iv=F.inv(frame[marker][mp]);other=[j for j in range(n)if j!=mp];images=[]
        for i in range(8):
            c=F.mul(frame[i][mp],iv);q=P.scalar(c)
            for h,j in enumerate(other):
                a=(frame[i][j]-F.mul(c,frame[marker][j]))%F.G
                if a:q[tuple(int(t==h)for t in range(n))]=a
            images.append(q)
        assert images[marker]==P.scalar(F.one)and(D or not images[1])and[P.encode(q)for q in images]==rr['affine_images']
        Q=[P.text(s,names,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names,images);zz={tuple(int(t==n-1)for t in range(n)):F.one};I=[q for q in Q if q]+[P.add(P.mul(PP,zz),P.scalar(-F.one))]
        if rr['original_border_Pf_indices']:
            assert rr['original_border_Pf_indices']==list(range(15));old8=[P.text(s,names,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8)for s in eight['images']]
            for j in rr['original_border_Pf_indices']:
                q=P.text(model['border_Phi'][j],tuple('w'+str(i)for i in range(9)),old9)
                if q:I.append(q)
        lift=rr['lift'];assert lift['status']=='EXACT_AFFINE_UNIT_IDENTITY'and[P.encode(q)for q in I]==lift['inputs'];W=[{tuple(m):dec(c)for m,c in q}for q in lift['weights']];assert len(W)==len(I);total={}
        for q,w in zip(I,W):total=P.add(total,P.mul(q,w))
        assert total==P.scalar(F.one),'full number-field positive identity'
        result.append({'origins':root['origins'],'kernel_dimension':n,'all_source_positive_unit_identity':True,'weight_terms':sum(map(len,W)),'original_border_Pf_indices':rr['original_border_Pf_indices']})
    return {'field_index':saved['field_index'],'degree':saved['degree'],'all_finite_ratios_and_infinity_covered':True,'D4_all15_source_5_positive_28_minor_identities':isD4,'root_exclusions':result}
