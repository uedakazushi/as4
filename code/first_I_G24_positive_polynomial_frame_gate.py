"""The accepted global G24 polynomial cubic regularization,at a new field.
All3630 polynomial identities are freshly constructed in context preparation.
"""
from flint import nmod_mat
from first_I_degree4_rank_syzygies import MONS,minor_record,sources,matrix_at,MI
from first_I_reflected_regular_points import archive


def gate(pt,C):
    G,LM,reducers,P,K,U,g,chart=C.G24_polynomial_frame;p=pt.p;k,t=pt.k,pt.tau
    assert int(g(k,t))%p,'new polynomial pivot g must be a unit'
    uv={j:int(u(k,t))%p for j,u in U.items()};assert all(uv.values()),'all polynomial u_j must be units'
    gv=[{m:int(c(k,t))%p for m,c in q.items()}for q in G];kv={j:{m:int(c(k,t))%p for m,c in q.items()}for j,q in K.items()};columns=[]
    for m,(j,shift)in reducers.items():
        f=gv[j]if j<15 or j==15 else kv[j];columns.append({tuple(a+b for a,b in zip(mon,shift)):c for mon,c in f.items()})
    assert len(columns)==429
    for i,vi,j,vj in chart['four_S_sources']:
        dd={}
        for h,v,scale in [(i,vi,uv[j]),(j,vj,-uv[i])]:
            for m,c in kv[h].items():at=list(m);at[v]+=1;at=tuple(at);dd[at]=(dd.get(at,0)+scale*c)%p
        columns.append(dd)
    Z=nmod_mat([[dd.get(m,0)for dd in columns]for m in MONS[4]],p);minor=minor_record(Z,p);assert minor['rank']==433
    if not hasattr(C,'G24_raw_source'):C.G24_raw_source=sources(C.scratch/'source')
    _,data=C.G24_raw_source;raw=matrix_at(data,k,t,p,675);Q2=nmod_mat(45,15,p);Q3=nmod_mat(165,135,p)
    for j in range(15):
        for row in data[45*j]:
            m=list(MONS[4][row]);m[0]-=2;c=int(raw[row,45*j]);Q2[MI[2][tuple(m)],j]=c
            for h in range(9):at=m[:];at[h]+=1;Q3[MI[3][tuple(at)],9*j+h]=c
    m2,m3=minor_record(Q2,p),minor_record(Q3,p);assert m2['rank']==15 and m3['rank']==117
    H=chart['H'];assert not pt.scalar(H)
    D=pt.nonzero(C.a0w['common_denominator'],'actual_original_Pf_D')
    return {'status':'G24_POSITIVE_POLYNOMIAL_CUBIC433_FRAME','actual433_minor':minor,'actual_Q2_minor':m2,'actual_Q3_minor':m3,'actual_original_Pf_D':D,'polynomial_g_unit':int(g(k,t))%p,'polynomial_u_units':{str(j):v for j,v in uv.items()},'old_G15_leading_zero':not gv[15][LM[15]]}
