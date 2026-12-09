#!/usr/bin/env python3
"""Fresh all-source proof of the D4 graph's107 closed AS exclusions."""
import argparse,hashlib,itertools,json,math,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,prepare,Point,a0_gates,coordinate_identities
from first_I_pencil_boundary_field import SOURCE
from first_I_unit_lift_probe import generate
from first_I_D4_kernel_flags import Z,O,X,at,encode,normalize,quadric_compose
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_D4_closed_exclusion.json.gz'
def dec(p):return fmpq_poly(list(map(fmpq,p)))
def matrix(M):return [[dec(p)for p in row]for row in M]
def at_matrix(M,p):return nmod_mat([[at(c,p)for c in row]for row in M],p.p)

def compute(candidate):
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_closed_verify';scratch.mkdir(parents=True,exist_ok=True);data=candidate['positive_pencil'];minor=candidate['pencil_minors'];flags=candidate['kernel_flags'];geom=archive(SOURCE);names=('m0','m1')+tuple('s'+str(i)for i in range(6));wc=fmpq_mpoly_ctx.get(names+('k','tau'));qc=fmpq_mpoly_ctx.get(('k','u'));k,u=qc.gens();A=X**4+2*X**3-6*X*X+2*X+1;B=X**3+X;cases=archive('research_inputs/first_I_D4_intersections.json')['records'];points=[Point(*r['witness']['reflected_point'],r['witness']['prime'])for r in cases];base=[]
    def embed(p):return qc.from_dict({(a,0):c for a,c in enumerate(p.coeffs())if c})
    for text,scaling,frozen in zip(geom['adapted_quadrics'],data['source_quadric_scalings'],data['primitive_full_quadrics']):
        q=fmpq_mpoly(text,wc);D=int(q.degrees()[-1]);assert D==scaling['tau_B_power'];raw={}
        for e,c in q.to_dict().items():m=e[:8];raw[m]=raw.get(m,Z)+c*X**int(e[-2])*A**int(e[-1])*B**(D-int(e[-1]))
        normalized={tuple(m):dec(p)for m,p in frozen};g=dec(scaling['polynomial_content']);assert all(raw.get(m,Z)==g*normalized.get(m,Z)for m in set(raw)|set(normalized))
        for pt in points:assert at(g,pt)and at(B,pt)
        base.append(normalized)
    E=[[fmpq_mpoly(s,qc)for s in row]for row in data['new_matrix_E6x8']];assert E[-1]==[qc.constant(1),-u]+[qc.constant(0)]*6
    for row,proof in zip(E[:5],data['positive_quadric_relations']):
        weights=list(map(dec,proof['weights']));full={}
        for w,q in zip(weights,base):
            for m,c in q.items():e=(m[0]+m[1],)+m[2:];full[e]=full.get(e,qc.constant(0))+embed(w*c)*u**int(m[0])
        g=fmpq_mpoly(proof['linear_row_content'],qc);expected={(2,)+(0,)*6:g*(u*row[0]+row[1])}
        for j in range(2,8):m=[0]*7;m[0]=1;m[j-1]=1;expected[tuple(m)]=g*row[j]
        assert all(full.get(m,qc.constant(0))==expected.get(m,qc.constant(0))for m in set(full)|set(expected));assert full.get((2,)+(0,)*6,qc.constant(0))!=expected[(2,)+(0,)*6]+1
        for pt in points:pt.nonzero(proof['linear_row_content'],'D4_new_pencil_row_content')
    # Full polynomial identities for all28 maximal minors,not point ranks.
    row_scales=[]
    for row in E:row_scales.append(math.lcm(*(int(c.denominator)for q in row for c in q.to_dict().values())))
    assert row_scales==minor['row_integer_scales'];EE=[[f*scale for f in row]for row,scale in zip(E,row_scales)];cache={};one=qc.constant(1);zero=qc.constant(0)
    def det(rows,cols):
        if not rows:return one
        key=rows,cols
        if key not in cache:cache[key]=sum(((-1)**j*EE[rows[0]][c]*det(rows[1:],cols[:j]+cols[j+1:])for j,c in enumerate(cols)),zero)
        return cache[key]
    product=fmpq_mpoly(minor['known_ratio_product'],qc);records={tuple(r['columns']):r for r in minor['records']};missing=[]
    for cols in itertools.combinations(range(8),6):
        raw=det(tuple(range(6)),cols)
        if 0 not in cols or 1 not in cols:assert not raw;missing.append(list(cols));continue
        r=records[cols];q=fmpq_mpoly(r['quotient'],qc);assert raw==product*q and q==fmpq_mpoly(r['parameter_content'],qc)*fmpq_mpoly(r['primitive_quotient'],qc)and int(q.degrees()[1])<=2
    assert missing==minor['all13_missing_marker_maximal_minors_zero']
    # Recreate the original source model for the Pfaffian and A0 bridge.
    spec=prepare(scratch/'raw');parent=scratch/'raw/work';model=json.loads((parent/'5889_double_surface_conditional_model.json').read_text());sources=json.loads((parent/'5894_double_surface_conditional_source_report.json').read_text());eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');root_reports=[[]for pt in points]
    for rec in flags['records']:
        ri=rec['root_index'];factor=fmpq_mpoly(minor['known_primitive_ratio_factors'][ri],qc);D=Z;N=Z
        for(a,b),c in factor.to_dict().items():assert b<=1;D+=c*X**int(a)if b else Z;N-=c*X**int(a)if not b else Z
        assert encode(D)==rec['u_denominator']and encode(N)==rec['u_numerator'];Er=[[sum((c*X**int(a)*(N if b else D)for(a,b),c in f.to_dict().items()),Z)for f in row]for row in E];frame=matrix(rec['original_kernel_coefficients']);n=rec['kernel_dimension']
        for row in Er:
            for h in range(n):assert not sum((c*frame[i][h]for i,c in enumerate(row)),Z)
        marker=frame[1];aligned=[[row[0]]+[marker[0]*row[j]-marker[j]*row[0]for j in range(1,n)]for row in frame]
        for h in range(n):
            g=Z
            for row in aligned:g=g.gcd(row[h])
            assert encode(g)==rec['aligned_column_contents'][h]
            for pt in points:assert at(g,pt)
            for row in aligned:row[h]/=g
        assert [[encode(p)for p in row]for row in aligned]==rec['marker_aligned_kernel']and not any(aligned[1][1:]);Q=[];qrecords=[]
        for j,q in enumerate(base):
            q,g=normalize(quadric_compose(q,aligned))
            if not g:continue
            Q.append(q);qrecords.append({'source_Q':j,'content':encode(g),'primitive_coefficients':[[list(m),encode(p)]for m,p in sorted(q.items())]})
            for pt in points:assert at(g,pt)
        assert qrecords==rec['restricted_quadrics'];L=matrix(rec['new_linear_rows'])
        for row,proof in zip(L,rec['positive_marker_relations']):
            weights=list(map(dec,proof['weights']));full={}
            for w,q in zip(weights,Q):
                for m,c in q.items():full[m]=full.get(m,Z)+w*c
            g=dec(proof['linear_content']);rhs={tuple(int(i==0)+int(i==j)for i in range(n)):g*p for j,p in enumerate(row)};assert all(full.get(m,Z)==rhs.get(m,Z)for m in set(full)|set(rhs));assert full.get((2,)+(0,)*(n-1),Z)!=rhs.get((2,)+(0,)*(n-1),Z)+g
            for pt in points:assert at(g,pt)
        F=None
        if ri in[0,2]:
            F=matrix(rec['second_kernel']);recipe=rec['second_kernel_recipe'];a,b=recipe['pivot_columns'];delta=L[0][a]*L[1][b]-L[0][b]*L[1][a];assert encode(delta)==recipe['minor'];free=[j for j in range(n)if j not in[a,b]];freshF=[[Z]*len(free)for j in range(n)]
            for h,j in enumerate(free):freshF[j][h]=delta;freshF[a][h]=-(L[0][j]*L[1][b]-L[0][b]*L[1][j]);freshF[b][h]=-(L[0][a]*L[1][j]-L[0][j]*L[1][a])
            for h in range(len(free)):
                g=Z
                for row in freshF:g=g.gcd(row[h])
                assert encode(g)==recipe['column_contents'][h]
                for pt in points:assert at(delta,pt)and at(g,pt)
                for row in freshF:row[h]/=g
            assert F==freshF
            for row in L:
                for h in range(len(free)):assert not sum((p*F[i][h]for i,p in enumerate(row)),Z)
            if ri==2:
                quotient=matrix(rec['final_marker_linear_quotients'])
                for q,row in zip(Q,quotient):assert quadric_compose(q,F)=={tuple(int(i==0)+int(i==j)for i in range(2)):p for j,p in enumerate(row)if p}
            else:
                point=[sum((aligned[i][j]*F[j][0]for j in range(3)),Z)for i in range(8)];assert list(map(encode,point))==rec['remaining_original_eight_point']
        for pi,pt in enumerate(points):
            assert at(D,pt)and at(marker[0],pt)and at(aligned[1][0],pt);assert at_matrix(frame,pt).rank()==n and at_matrix(Er,pt).rank()==8-n
            report={'root_index':ri,'pencil_rank':8-n,'kernel_dimension':n,'all_exact_positive_quadric_relations':True}
            if ri==0:
                assert at(F[0][0],pt);adapted=[at(p,pt)for p in point];assert adapted[1];old8=[int(pt.poly(s,names)(*adapted))for s in geom['original_eight_images']];old9=[int(pt.poly(s,tuple('u'+str(i)for i in range(8)))(*old8))for s in eight['images']];value=int(pt.poly(model['border_Phi'][0],tuple('w'+str(i)for i in range(9)))(*old9));assert value;pt.nonzero(model['parameter_contents'][15],'original_border_Pf0_content');report.update(remaining_original_eight_point=adapted,original_Pf0_value=value,original_Pf0_content_is_unit=True)
            elif ri==1:assert at_matrix(L,pt).rank()==3;report['new_linear_rank']=3
            else:assert at(F[0][0],pt)and not F[0][1]and at_matrix(quotient,pt).rank()==2;report['final_marker_linear_quotient_rank']=2
            root_reports[pi].append(report)
        print('PASS_D4_EXACT_KERNEL_FLAG',ri,'seconds',time.monotonic()-start,flush=True)
    units=generate(scratch/'units')['S21_factors'];cases_out=[]
    for pi,(rec,pt)in enumerate(zip(cases,points)):
        op=Point(pow(pt.k,-1,pt.p),pt.tau,pt.p)
        for s in units:pt.nonzero(s,'D4_reflected_S21');op.nonzero(s,'D4_original_S21')
        for s in model['parameter_contents']+sources['extra_parameter_contents']+[model['embedding_common_denominator']]:pt.nonzero(s,'D4_original_source_normalization')
        a0=a0_gates(pt,model,archive(spec['archive_sources'][4]['archive']),archive(spec['archive_sources'][7]['archive']),archive(spec['archive_sources'][5]['archive']))
        factors=[pt.univariate(s)for s in minor['known_primitive_ratio_factors']];assert all(q.degree()==1 for q in factors);roots=[-int(q[0])*pow(int(q[1]),-1,pt.p)%pt.p for q in factors];assert len(set(roots))==3
        qs=[]
        for q in minor['records']:pt.nonzero(q['parameter_content'],'D4_minor_quotient_content');qs.append(pt.univariate(q['primitive_quotient']))
        ia=next(j for j,q in enumerate(qs)if q.degree()==2);qa=qs[ia];pair=None
        for ib,q in enumerate(qs):
            for c in range(1,20):
                qb=qa+c*q
                if qb.degree()==2 and qa.gcd(qb).degree()==0:pair=ib,c,qb;break
            if pair:break
        assert pair;ib,c,qb=pair;syl=[[int(qa[2]),int(qa[1]),int(qa[0]),0],[0,int(qa[2]),int(qa[1]),int(qa[0])],[int(qb[2]),int(qb[1]),int(qb[0]),0],[0,int(qb[2]),int(qb[1]),int(qb[0])]];sdet=int(nmod_mat(syl,pt.p).det());assert sdet;inf=nmod_mat([[int(pt.univariate(s)[1])for s in row]for row in data['new_matrix_E6x8']],pt.p);assert inf.rank()==6
        cases_out.append({'field_degree':rec['field_degree'],'curve':rec['curve'],'witness':rec['witness'],'A0_regularity':a0,'three_ratio_roots':roots,'root_exclusions':root_reports[pi],'quotient_pair':[ia,ib,c],'quotient_Sylvester_determinant':sdet,'infinity_rank':6})
    coords=coordinate_identities(model,json.loads((parent/'5900_conditional_parameter_module.json').read_text())['targets'],eight,geom,points);assert time.monotonic()-start<600;pins=[SOURCE,'research_inputs/first_I_D4_intersections.json','research_inputs/first_I_D4_quadric_pencil_discovery.json.gz']
    report={'status':'ALL107_D4_CLOSED_COEFFICIENT_PAIRS_NON_AS','certificate':candidate,'cases':cases_out,'fresh_all15_original_D4_quadric_normalizations':True,'fresh_all5_positive_pencil_relations':True,'fresh_all28_maximal_minor_identities':True,'actual_positive_marker_relation_changes_rejected':True,'fresh_original_coordinates_and_G6':coords,'fresh_original_source_binary_sha256':spec['fresh_source_sha256'],'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},'proof_logic':['The original Q restrictions and all5 positive marker-linear pencil relations are checked on the D4 rational graph,with all used units in both fields.','All28 maximal minors are checked as QQ[k,u] identities;13 missing-marker minors vanish and all15 others have the known three-root divisor. Coprime quadratic quotients and rank6 infinity prove full ratio coverage.','Exact polynomial kernels and positive marker-linear flags exclude the second root directly and the third after a second marker factorization.','At the first root two positive marker-linears leave exactly one projective point. The original Pfaffian0 is nonzero there,with unit original content,so this point is forbidden. The Pfaffian lower bound comes from a specified nonzero field element,not a vanishing inference from finite ranks.','Original A0 regularity and the fresh coordinate/fixedG6 identities exclude the remaining both-marker-zero part. All107 pairs and both signs are covered.'],'limits':['Other boundary/rank/coverage obligations and full AS4 classification remain open.','Inherited original-source and fixedG6 independent audit statuses are retained.']};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    if args.generate:candidate={'positive_pencil':archive('research_inputs/first_I_D4_quadric_pencil_discovery.json.gz'),'pencil_minors':json.loads((ROOT/'work/first_I_D4_pencil_minors/discovery.json').read_text()),'kernel_flags':json.loads((ROOT/'work/first_I_D4_kernel_flags/discovery.json').read_text())};r=compute(candidate);write_new_archive(ROOT/CERT,r)
    else:r=archive(CERT);assert compute(r['certificate'])==r,'D4 closed-exclusion replay mismatch'
