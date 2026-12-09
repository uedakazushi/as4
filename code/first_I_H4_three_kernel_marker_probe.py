#!/usr/bin/env python3
"""Exact two-step marker reduction on H4;finite ranks are lower bounds only."""
import itertools,json,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_H4_three_kernel_marker';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'discovery.json').exists(),'do not repeat completed marker stage'
    def expired(a,b):raise TimeoutError('600-second exact H4 three-kernel marker stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);data=json.loads((ROOT/'work/first_I_H4_marker_linear_relations/discovery.json').read_text());profile=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile'];pc=fmpq_mpoly_ctx.get(('k','tau'));H=fmpq_mpoly(profile['H4'],pc);wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5))+('k','tau'));points=[Point(548,410),Point(37,973,1013)];ell=[[fmpq_mpoly(s,pc)for s in row]for row in data['new_linears']];a,b=1,2;free=[0,3,4];delta=ell[0][a]*ell[1][b]-ell[0][b]*ell[1][a];F=[[pc.constant(0)for h in free]for j in range(5)]
    for h,j in enumerate(free):F[j][h]=delta;F[a][h]=-(ell[0][j]*ell[1][b]-ell[0][b]*ell[1][j]);F[b][h]=-(ell[0][a]*ell[1][j]-ell[0][j]*ell[1][a])
    for row in ell:
        for h in range(3):assert not sum((c*F[j][h]for j,c in enumerate(row)),pc.constant(0))
    contents=[]
    for h in range(3):
        g=pc.constant(0)
        for j in range(5):F[j][h]%=H;g=g.gcd(F[j][h])
        assert g and g%H;contents.append(str(g))
        for pt in points:pt.nonzero(str(g),'three_kernel_column_content')
        for j in range(5):F[j][h]//=g
    for row in ell:
        for h in range(3):assert not(sum((c*F[j][h]for j,c in enumerate(row)),pc.constant(0))%H)
    for pt in points:
        assert nmod_mat([[pt.scalar(str(c))for c in row]for row in F],pt.p).rank()==3;pt.nonzero(str(F[0][0]),'new_z0_marker_scale');assert not F[0][1]and not F[0][2]
    m2=[tuple(z.count(i)for i in range(3))for z in itertools.combinations_with_replacement(range(3),2)];cache={}
    def pair(i,j):
        key=tuple(sorted((i,j)))
        if key not in cache:
            out={m:pc.constant(0)for m in m2}
            for h in range(3):
                for l in range(3):m=tuple(int(u==h)+int(u==l)for u in range(3));out[m]+=(F[i][h]*F[j][l])%H
            cache[key]={m:c%H for m,c in out.items()}
        return cache[key]
    transformed=[fmpq_mpoly(s,wc)for s in data['transformed_primitive_quadrics']];restricted=[]
    for qi,q in enumerate(transformed):
        groups={}
        for e,c in q.to_dict().items():groups.setdefault(e[:5],{})[e[5:]]=c
        out={m:pc.constant(0)for m in m2}
        for m,dd in groups.items():
            ij=[i for i,a in enumerate(m)for h in range(a)];assert len(ij)==2;c=pc.from_dict(dd)%H
            for mm,d in pair(*ij).items():out[mm]+=(c*d)%H
        out={m:c%H for m,c in out.items()};assert all(not c for m,c in out.items()if not m[0]),('non-marker quadric coefficient',qi);restricted.append({m:c for m,c in out.items()if c});print('H4_THREE_KERNEL_QUADRIC_MARKER_FACTOR',qi,'seconds',time.monotonic()-start,flush=True)
    linear=[[q.get(tuple(int(i==0)+int(i==j)for i in range(3)),pc.constant(0))for j in range(3)]for q in restricted];records=[]
    for pt in points:
        A=nmod_mat([[pt.scalar(str(c))for c in row]for row in linear],pt.p);assert A.rank()==3;selected=None
        for rows in itertools.combinations(range(7),3):
            d=int(nmod_mat([[A[i,j]for j in range(3)]for i in rows],pt.p).det())
            if d:selected=list(rows),d;break
        assert selected;records.append({'prime':pt.p,'point':[pt.k,pt.tau],'linear_quotient_rank':3,'minor_rows':selected[0],'minor_value':selected[1],'old_marker_scale':pt.scalar(str(F[0][0]))})
    assert time.monotonic()-start<600;signal.alarm(0);report={'status':'EXACT_H4_TWO_STEP_QUADRIC_MARKER_EXCLUSION_REQUIRES_SOURCE_ADOPTION','new_three_kernel_coefficients':[[str(c)for c in row]for row in F],'kernel_column_contents':contents,'all6_new_linear_kernel_components_exact_mod_H4':True,'all7_restricted_quadrics_have_new_marker_factor_exact_mod_H4':True,'seven_linear_quotients':[[str(c)for c in row]for row in linear],'rank3_unit_witnesses':records,'proof_logic':'On the old marker-nonzero patch,the two positive quadric combinations force two new linears. The3-column frame spans their kernel. Every restricted original quadric has the new marker factor;the seven linear quotients span all three variables by a nonzero3minor. Thus no marker-nonzero solution exists.'};(scratch/'discovery.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
