#!/usr/bin/env python3
"""Cubic-kernel base change gives the UNIFORM Q4 rank bound447.

The char0 cubic rank<=117 and generic PA0 membership are accepted written
dependencies, not inferred from finite-field ranks. This file verifies
the exact polynomial Q*m source layout and the finite minor witnesses
used by the new local-kernel base-change argument.
"""
import argparse,hashlib,itertools,json,struct,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,prepare,Point

MONS={d:[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),d)]for d in (2,3,4)}
MI={d:{m:i for i,m in enumerate(ms)}for d,ms in MONS.items()}

def sources(scratch):
    spec=prepare(scratch);base=scratch/'work';raw=(base/'5894_double_surface_conditional_708_plus9.bin').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==spec['fresh_source_sha256'];pos=16;data=[]
    for col in range(717):
        key,n=struct.unpack_from('<II',raw,pos);pos+=8;dd={}
        for _ in range(n):
            word,nt=struct.unpack_from('<QI',raw,pos);pos+=12;m=tuple((word>>(4*j))&15 for j in range(9));assert sum(m)==4;terms=[]
            for _ in range(nt):
                ex,ln=struct.unpack_from('<II',raw,pos);pos+=8;c=int(raw[pos:pos+ln]);pos+=ln;terms.append((ex&255,ex>>8,c))
            dd[MI[4][m]]=tuple(sorted(terms))
        data.append(dd)
    assert pos==len(raw)
    # Literal polynomial equality, not just a point specialization.
    for i in range(15):
        q={}
        for row,terms in data[45*i].items():
            m=list(MONS[4][row]);m[0]-=2;assert min(m)>=0;q[tuple(m)]=terms
        for j,w in enumerate(MONS[2]):
            shifted={MI[4][tuple(a+b for a,b in zip(m,w))]:ts for m,ts in q.items()}
            assert shifted==data[45*i+j],('literal Q*quadratic source',i,j)
    return spec,data

def matrix_at(data,k,tau,p,count=708):
    cache={}
    def val(ts):
        out=0
        for a,b,c in ts:
            if (a,b)not in cache:cache[a,b]=pow(k,a,p)*pow(tau,b,p)%p
            out+=c*cache[a,b]
        return out%p
    return nmod_mat([[val(dd[i])if i in dd else 0 for dd in data[:count]]for i in range(495)],p)

def minor_record(M,p):
    R,r=M.rref();cols=[next(j for j in range(M.ncols())if R[i,j])for i in range(r)]
    T=nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p);S,rank=T.rref();assert rank==r
    rows=[next(j for j in range(M.nrows())if S[i,j])for i in range(r)]
    determinant=int(nmod_mat([[M[i,j]for j in cols]for i in rows],p).det());assert determinant
    return {'rank':r,'rows':rows,'columns':cols,'determinant_modp':determinant}

def compute(scratch,k=8,tau=9,p=1009,exploratory=False):
    start=time.monotonic();spec,data=sources(scratch/'raw');M=matrix_at(data,k,tau,p);Q4=nmod_mat([[M[i,j]for j in range(675)]for i in range(495)],p)
    quadrics=[]
    for i in range(15):
        q={}
        for row in data[45*i]:
            m=list(MONS[4][row]);m[0]-=2;q[MI[2][tuple(m)]]=int(M[row,45*i])
        quadrics.append(q)
    C=nmod_mat(165,135,p)
    for i,q in enumerate(quadrics):
        for v in range(9):
            for row,c in q.items():
                m=list(MONS[2][row]);m[v]+=1;C[MI[3][tuple(m)],9*i+v]=c
    N,dim=C.nullspace();assert C.rank()==117 and dim==18
    B=nmod_mat(675,9*dim+105,p)
    for a in range(dim):
        for v in range(9):
            for i in range(15):
                for u in range(9):
                    m=[0]*9;m[u]+=1;m[v]+=1;row=45*i+MI[2][tuple(m)]
                    B[row,9*a+v]=(int(B[row,9*a+v])+int(N[9*i+u,a]))%p
    col=9*dim
    for i in range(15):
        for j in range(i):
            for row,c in quadrics[j].items():B[45*i+row,col]=c
            for row,c in quadrics[i].items():B[45*j+row,col]=-c
            col+=1
    assert Q4*B==nmod_mat(495,267,p)
    c3=minor_record(C,p);syzygies=minor_record(B,p);q4=minor_record(Q4,p);s708=minor_record(M,p)
    print('DEGREE4_WITNESS_RANKS','cubic',c3['rank'],'syzygies',syzygies['rank'],'Q4',q4['rank'],'S708',s708['rank'],flush=True)
    if exploratory:return {'point':[k,tau,p],'cubic':c3['rank'],'syzygies':syzygies['rank'],'Q4':q4['rank'],'S708':s708['rank']}
    assert syzygies['rank']==228 and q4['rank']==433 and s708['rank']==466
    # Full original PA0 point vector and an actual changed target.
    full=matrix_at(data,k,tau,p,717);point=Point(k,tau,p);coeff=[point.scalar(t)for t in spec['A0']['linear_coefficients']]
    target=[sum(int(full[i,708+j])*coeff[j]for j in range(9))%p for i in range(495)]
    augmented=nmod_mat([row+[target[i]]for i,row in enumerate(M.tolist())],p);assert augmented.rank()==466
    L,ldim=M.transpose().nullspace();assert ldim==29;bad=next(i for i in range(495)if L[i,0]);changed=target[:];changed[bad]=(changed[bad]+1)%p
    assert nmod_mat([row+[changed[i]]for i,row in enumerate(M.tolist())],p).rank()==467
    pins=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json',
        'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_GENERIC_ORIGINAL_EXCLUSION.tex']
    result={'status':'UNIFORM_Q4_RANK_LE447_AND_AUGMENTED_ORIGINAL708_RANK_LE480_NOT_SHARP',
        'exact_literal_all675_Q_times_monomial_sources':True,'source_binary_sha256':spec['fresh_source_sha256'],
        'point':{'prime':p,'k':k,'tau':tau},'cubic_rank_minor':c3,'linear_kernel_dimension':18,
        'degree4_syzygy_columns':{'linear_kernel_times_w':162,'Koszul':105,'full267_source_identities_modp':True,'rank_minor':syzygies},
        'Q4_rank_minor':q4,'S708_rank_minor':s708,'actual_target_plus_one_rank467':{'row':bad,'rejected':True},
        'accepted_written_dependencies':['Exact generic cubic upper bound117 from truncated degree3 Buchberger, with all65 identities.','Generic original PA0 membership in Q15*quadratics plus original33 Pfaffians.'],
        'new_proof_step':'Rank117 kernel is free and commutes with reduction in the local integral parameter ring. Its9 multiples and105 Koszul columns lift the modp rank228. Hence generic Q4 rank<=675-228=447, and polynomial minors extend this bound everywhere. Adding33 Pfaffians and the existing generic PA0 identity gives global augmented rank<=480. The desired sharp bound433/466 still lacks14 generic syzygies.',
        'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
        'limits':['This does not establish the desired sharp433/466 upper bound or A0 membership at a rank466 closed point.','No uniform lower bound466 asserted.','Cubic and original generic-A0 dependencies retain their independent audit statuses.','Finite-field ranks are used only as nonzero-minor lower bounds, with exact kernel base change justified in the proof.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();scratch=ROOT/'work/first_I_degree4_rank_syzygies';scratch.mkdir(parents=True,exist_ok=True);result=compute(scratch)
    path=ROOT/'certificates/first_I_uniform_degree4_rank.json'
    if args.generate:
        assert not path.exists(),'do not overwrite fixed expected evidence';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'uniform rank witness mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
