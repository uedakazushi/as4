#!/usr/bin/env python3
"""Positive generic containment via an EXACT fixed triangular quotient.

All62 characteristic-zero rows are checked for both Pfaffians. The kernel
of this particular projection is its433 monic triangular columns; no
degree-four Groebner confluence or whole-Q4 rank upper bound is assumed.
"""
import argparse,hashlib,json,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,prepare,Point
from first_I_Pf_quotient_inputs import load_columns,NAMES,FIXED
from first_I_double_cubic_generic_exclusion import Division
from first_I_other_curves_rank_bound import raw_pfaffians,extra_pfaffians
from first_I_degree4_rank_syzygies import MONS,MI
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_extra_Pf_generic_membership.json.gz'

def read_candidate(ctx):
    base=ROOT/'work/first_I_Pf_grid_primitive_coefficient_discovery';c=json.loads((base/'candidate.json').read_text());assert c['status']=='RATIONAL_TWO_PARAMETER_COEFFICIENT_CANDIDATE_REQUIRES_ALL62_QQ_ROWS'and c['shape']==[33,2,76,32]
    assert hashlib.sha256((base/'grid_input.txt').read_bytes()).hexdigest()==c['source_input_sha256'];values=c['coefficients'];assert len(values)==33*2*76*32;weights=[]
    for index in range(66):
        dd={}
        for ab,(n,d)in enumerate(values[index*76*32:(index+1)*76*32]):
            assert d>0 and max(abs(n).bit_length(),d.bit_length())<=4096,'finite candidate coefficient gate'
            if n:dd[ab//32,ab%32]=fmpq(n,d)
        weights.append(ctx.from_dict(dd))
    return {'numerator_weights_source_then_extra':[str(p)for p in weights],'denominators':c['candidate_denominators']}

def compute(weights):
    start=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));columns,hashes=load_columns();factors=[fmpq_mpoly(r['polynomial'],ctx)for r in archive('research_inputs/first_I_A0_scalar_factors.json')['factors']];powers=[[ctx.constant(1),f]for f in factors];nums=[fmpq_mpoly(s,ctx)for s in weights['numerator_weights_source_then_extra']];D=[fmpq_mpoly(s,ctx)for s in weights['denominators']];assert len(nums)==66 and len(D)==2 and all(D)
    scratch=ROOT/'work/first_I_extra_Pf_generic_membership_verify';spec=prepare(scratch/'raw');engine=Division(archive(spec['archive_sources'][4]['archive']));texts=raw_pfaffians(scratch/'raw')+extra_pfaffians(scratch/'raw');assert len(texts)==35
    for name,text in zip(NAMES,texts):assert columns[name]['source_text_sha256']==hashlib.sha256(text.encode()).hexdigest(),('fresh original source mismatch',name)
    standard=sorted(m for m in MONS[4]if m not in engine.reducers);assert len(standard)==62;decoded=[]
    for name in NAMES:
        dd={}
        for m,c in columns[name]['remainder']:
            m=tuple(m);assert m in standard and m not in dd;core=fmpq_mpoly(c['factor_free_rational_coefficient_core'],ctx);v=c['signed_fixed_factor_valuations'];assert core and len(v)==19 and all(-128<=e<=128 for e in v);dd[m]=(core,v)
        decoded.append(dd)
    def power(i,n):
        assert 0<=n<=256
        while len(powers[i])<=n:powers[i].append(powers[i][-1]*factors[i])
        return powers[i][n]
    zero=ctx.constant(0);checks=0;corruption=None
    for row,m in enumerate(standard):
        assert time.monotonic()-start<600,'600-second all-row membership gate';cells=[dd.get(m,(zero,[0]*19))for dd in decoded];minimum=[min(v[i]for core,v in cells if core)for i in range(19)];scaled=[]
        for core,v in cells:
            p=core
            if core:
                for i,e in enumerate(minimum):
                    if v[i]!=e:p=p*power(i,v[i]-e)
            scaled.append(p)
        for e in range(2):
            image=sum((nums[2*j+e]*scaled[j]for j in range(33)),zero);target=D[e]*scaled[33+e];assert image==target,('failed exact quotient row',row,e,m);checks+=1
            if corruption is None and e==0 and scaled[0]:
                bad=sum(((nums[2*j]+(1 if j==0 else 0))*scaled[j]for j in range(33)),zero);assert bad!=target;corruption={'changed_source_weight':0,'extra':0,'row':row,'monomial':list(m),'rejected':True}
        if row%10==0:print('EXACT_QQ_QUOTIENT_ROWS',row+1,'of62','both_extra','seconds',time.monotonic()-start,flush=True)
    assert checks==124 and corruption
    # Full495 original source rows at a separate finite point cross-check the
    # projection table; this check is not substituted for the QQ proof above.
    p=Point(8,9,1013);prime=p.p;basis=sorted((m for m in engine.reducers if sum(m)==4),key=engine.key,reverse=True);assert len(basis)==433
    gv=[{m:int(c.num(p.k,p.tau))%prime*pow(int(c.den(p.k,p.tau))%prime,-1,prime)%prime for m,c in f.items()}for f in engine.G];bc=[]
    for lm in basis:
        j,shift=engine.reducers[lm];bc.append({engine.add(m,shift):c for m,c in gv[j].items()})
    B=nmod_mat([[f.get(m,0)for f in bc]for m in MONS[4]],prime);rr=[MI[4][m]for m in basis];T=nmod_mat([[B[i,j]for j in range(433)]for i in rr],prime);assert int(T.det())==1
    raw=[p.poly(text,tuple('w'+str(i)for i in range(9))).to_dict()for text in texts];N=[p.scalar(str(q))for q in nums];ds=[p.scalar(str(q))for q in D];vectors=[]
    for e in range(2):vectors.append([(ds[e]*raw[33+e].get(m,0)-sum(N[2*j+e]*raw[j].get(m,0)for j in range(33)))%prime for m in MONS[4]])
    rhs=nmod_mat([[vectors[e][i]for e in range(2)]for i in rr],prime);solution=T.solve(rhs);full=nmod_mat([[vectors[e][i]for e in range(2)]for i in range(495)],prime);assert B*solution==full
    changed=nmod_mat(full.tolist(),prime);badrow=MI[4][standard[0]];changed[badrow,0]=(int(changed[badrow,0])+1)%prime;assert B*solution!=changed
    pins=[FIXED,'research_inputs/first_I_A0_scalar_factors.json',spec['archive_sources'][4]['archive']]
    assert time.monotonic()-start<600
    report={'status':'BOTH_EXTRA_PF_IN_GENERIC_FIXED433_FRAME_PLUS_OLD33_BY_ALL124_QQ_QUOTIENT_IDENTITIES',
            'weights':weights,'all62_rows_each_extra_exact_QQ':True,'exact_parameter_cross_products':checks,'fresh_all35_original_source_text_hashes':True,'source_binary_sha256':spec['fresh_source_sha256'],
            'actual_changed_weight_rejected':corruption,'full495_original_source_modular_cross_check':{'prime':prime,'point':[p.k,p.tau],'monic_triangular433_determinant':1,'both_targets_all495':True,'actual_changed_nonpivot_row_rejected':badrow},
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'proof_logic':['The433 selected monic multiples have distinct leading monomials. Deterministic triangular elimination defines a linear projection with exactly this kernel,without a Groebner confluence assumption.','All35 frozen characteristic-zero quotients were computed by that exact elimination in the bounded generation stage. Fresh original source hashes are rebound here; all124 rational-polynomial quotient identities are newly checked.','Zero quotient of D_e*extra_e-sum N_je*old_j is a positive containment in that433-dimensional specific subspace. D_e is a nonzero rational polynomial,so invertible only in the generic coefficient field.','The polynomial frameZprime has the same generic span by the accepted cubic regularization proof. Generic rank of Zprime,old33,extra2,andPA0 is therefore at most466. Closed fields still require their own nonzero466 minors and original15/117 ranks and exclusion gates.'],
            'limits':['No uniform whole-Q4 upper433 asserted.','The initial35 exact quotient generation is reused,not independently reexecuted in this verifier.','The full495 displayed numerical cross-check is finite-field;the characteristic-zero positive containment uses the exact124 rows and the triangular-kernel argument.','No new closed AS exclusion is inferred until the closed minors and gates are checked.']}
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();ctx=fmpq_mpoly_ctx.get(('k','tau'))
    if a.generate:assert not(ROOT/CERT).exists(),'do not replace fixed certificate';w=read_candidate(ctx);r=compute(w);write_new_archive(ROOT/CERT,r)
    else:gold=archive(CERT);r=compute(gold['weights']);assert r==gold,'extra-Pf generic positive containment replay mismatch'
