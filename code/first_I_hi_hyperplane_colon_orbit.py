#!/usr/bin/env python3
"""Positive generic four-hyperplane colon cycle above canonical nil planes.

600s/2GiB,degree100/40000bit/one million field products unchanged.
All interpolation is bounded and accepted only by original exact products.
No full hyperplane inventory or stopped six-point RREF is performed.
"""
import itertools,json,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_hi_canonical_plane_orbit import run as plane_orbit
from bounded_modular_quartic_division import divide
from first_I_hi_native_quotient import encode_field


def run():
    start=time.monotonic();plane_report,data=plane_orbit();signal.alarm(max(1,int(600-(time.monotonic()-start))));B,F,Q,up,um,R,W,planes,pool,evalB,evalF,evalQ=data;one,zero=Q.one,Q.zero;units=[]
    def total(values):return sum(values,zero)
    def dot(a,b):return total(x*y for x,y in zip(a,b))
    def det(M):
        out=zero;n=len(M)
        for p in itertools.permutations(range(n)):
            v=one
            for i,j in enumerate(p):v*=M[i][j]
            out+=(-1 if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2 else 1)*v
        return out
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    def normalize(vector,label):
        pivot=next(j for j,c in enumerate(vector)if c);indices=[j for j in range(len(vector))if j!=pivot];out=[zero]*len(vector);out[pivot]=one;metadata=[]
        for k in range(0,len(indices),4):
            ix=indices[k:k+4];values,meta=divide(Q,vector[pivot],[vector[j]for j in ix]);metadata.append(meta)
            for j,c in zip(ix,values):out[j]=c
        assert all(vector[pivot]*a==b for a,b in zip(out,vector));print('HI_PROJECTIVE_FUNCTIONAL_NORMALIZED',label,'products',F.multiplications,'seconds',time.monotonic()-start,flush=True);return out,pivot,metadata
    def plane_ann(parent,x,ann,label):
        N=colmatrix(ann,x);lam=None
        for a,b in itertools.combinations(range(4),2):
            v=[N[1][a]*N[2][b]-N[2][a]*N[1][b],N[2][a]*N[0][b]-N[0][a]*N[2][b],N[0][a]*N[1][b]-N[1][a]*N[0][b]]
            if any(v):lam=v;break
        assert lam is not None and all(not total(lam[i]*N[i][j]for i in range(3))for j in range(4))
        q=[total(lam[i]*ann[i][j]for i in range(3))for j in range(6)];normal,pivot,meta=normalize(q,label)
        for g in[parent,x]:
            assert all(not total(normal[k]*total(R[k][4*a+b]*g[b]for b in range(4))for k in range(6))for a in range(4))
        return normal,meta
    pu,eu,au,annu=planes[0];pm,em,am,annm=planes[1];qp,qpm=plane_ann(pu,eu,annu,'plus');qm,qmm=plane_ann(pm,em,annm,'minus');parents=[[pu,eu],[pm,em]];qs=[qp,qm];records=[];x=[one,zero,zero,zero];hyper_generators=[x]
    def xoutside(h,parent):
        l=next(j for j,c in enumerate(h)if c==one)
        for k in range(4):
            if k==l:continue
            v=[zero]*4;v[k]=one;v[l]=-h[k]
            for cols in itertools.combinations(range(4),3):
                value=det([[row[j]for j in cols]for row in parent+[v]])
                if value:assert not dot(h,v);units.append(('hyperplane_parent_independence',value));return v
        raise AssertionError('No hyperplane generator outside its canonical parent')
    # The starting H0 is <up,eta+,e0>;its last normal coordinate is constant.
    initial=[(-1 if j%2 else 1)*det([[row[k]for k in range(4)if k!=j]for row in parents[0]+[x]])for j in range(4)];assert initial[3]
    for k in range(4):
        side=k%2;q=qs[side];raw=[total(q[j]*total(R[j][4*a+b]*x[b]for b in range(4))for j in range(6))for a in range(4)];h,pivot,meta=normalize(raw,'hyper'+str(k+1));units.append(('hyperplane_colon_nonzero',raw[pivot]));opposite=parents[1-side];assert all(not dot(h,v)for v in opposite),'next canonical parent is not contained in actual colon'
        records.append({'parent_side':side,'new_generator':x,'actual_colon_equation':h,'raw_nonzero_pivot':raw[pivot],'normalization':meta});print('HI_HYPERPLANE_COLON_STEP',k+1,'products',F.multiplications,'seconds',time.monotonic()-start,flush=True)
        if k<3:x=xoutside(h,opposite);hyper_generators.append(x)
    last=records[-1]['actual_colon_equation'];assert all(not(last[i]*initial[j]-last[j]*initial[i])for i,j in itertools.combinations(range(4),2)),'hyperplane cycle did not close'
    assert all(not dot(initial,v)for v in parents[0]+[hyper_generators[0]])
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    report={'status':'HI_GENERIC_CANONICAL_FOUR_PLANE_AND_FOUR_HYPERPLANE_E2_COLON_CYCLES_EXACT','plane_cycle':plane_report,'plus_plane_E2_annihilator':[enc(c)for c in qp],'minus_plane_E2_annihilator':[enc(c)for c in qm],'plane_annihilator_normalizations':[qpm,qmm],'hyperplane_records':[{'parent_side':r['parent_side'],'new_generator':[enc(c)for c in r['new_generator']],'actual_colon_equation':[enc(c)for c in r['actual_colon_equation']],'raw_nonzero_pivot':enc(r['raw_nonzero_pivot']),'normalization':r['normalization']}for r in records],'initial_hyperplane_equation':[enc(c)for c in initial],'all_original_hyperplane_kernel_products_and_parent_incidences_exact':True,'all_six_projective_closing_wedges_zero':True,'limits':['The all-degree Frobenius reduction and localization-unit norms must be proved before uniform closedAS is adopted.']}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report,(B,F,Q,up,um,R,W,planes,qs,records,initial,units,pool,evalB,evalF,evalQ)


if __name__=='__main__':
    r,data=run();p=ROOT/'work/first_I_hi_hyperplane_colon_orbit.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
