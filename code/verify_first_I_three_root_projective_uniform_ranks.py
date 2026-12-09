#!/usr/bin/env python3
"""Extend intrinsic known-root ranks to all three projective root charts."""
import argparse,hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from verify_first_I_three_root_uniform_kernel_ranks import compute as affine_replay
from first_I_uniform_cubic_rank import generate
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_three_root_projective_uniform_ranks.json.gz'
def compute():
    start=time.monotonic();base=affine_replay();assert base==archive('certificates/first_I_three_root_uniform_kernel_ranks.json.gz')
    scratch=ROOT/'work/first_I_three_root_projective_uniform_ranks_verify';scratch.mkdir(parents=True,exist_ok=True);pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','tau','u'));k,t=pc.gens();O=pc.constant(1);factors=[(k+1,-O),(k**3-k*k*t+3*k*k-k*t-k-3,-k*k+3*k*t+1),(k*((k+1)*t-8*k-4),8*k-2)]
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');frozen=archive('research_inputs/first_I_pencil_quotient_discovery.json.gz');E=[[fmpq_mpoly(s,uc)for s in row]for row in geom['matrix_E6x8']];assert all(int(p.degrees()[2])<=1 for row in E for p in row if p);Q=[fmpq_mpoly(r['primitive_quotient'],uc)for r in frozen['all15_quotient_probe']['records']];assert all(int(q.degrees()[2])==2 for q in Q)
    S21=generate(scratch/'units')['S21_factors'];extra=base['additional_parameter_gates'];deltas=[str(a*d-b*c)for i,(a,b)in enumerate(factors)for c,d in factors[:i]];open_gates=S21+[extra['D4']]+extra['H4_H6']+deltas;controls=[]
    for infinity_root in[1,2]:
        pt=None
        for kval in[4,6,7,9,10,11]:
            tval=(kval+2-3*pow(kval,-1,1009))%1009 if infinity_root==1 else(8*kval+4)*pow(kval+1,-1,1009)%1009
            candidate=Point(kval,tval)
            if all(candidate.scalar(s)for s in open_gates):pt=candidate;break
        assert pt is not None,'bounded infinity-control search exhausted';record={'point':[pt.k,pt.tau],'prime':pt.p,'known_root_at_infinity':infinity_root,'roots':[]}
        for ri,(a,b)in enumerate(factors):
            av,bv=pt.scalar(str(a)),pt.scalar(str(b));N,D=(-bv)%pt.p,av;assert N or D
            if ri==infinity_root:assert D==0 and N
            values=[]
            for row in E:
                rr=[]
                for p in row:
                    value=sum(int(c.numerator)*pow(int(c.denominator),-1,pt.p)*pow(pt.k,int(x),pt.p)*pow(pt.tau,int(y),pt.p)*(N if u else D)for(x,y,u),c in p.to_dict().items())%pt.p;rr.append(value)
                values.append(rr)
            rank=nmod_mat(values,pt.p).rank();assert rank==[5,5,4][ri]
            qvals=[]
            for q in Q:qvals.append(sum(int(c.numerator)*pow(int(c.denominator),-1,pt.p)*pow(pt.k,int(x),pt.p)*pow(pt.tau,int(y),pt.p)*pow(N,int(u),pt.p)*pow(D,2-int(u),pt.p)for(x,y,u),c in q.to_dict().items())%pt.p)
            assert any(qvals);record['roots'].append({'root':ri,'homogeneous_coordinates':[N,D],'pencil_rank':rank,'some_homogeneous_quotient_nonzero':True})
        controls.append(record)
    pins=['certificates/first_I_three_root_uniform_kernel_ranks.json.gz','certificates/first_I_pencil_exception_support.json.gz','research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz','research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz']
    result={'status':'ALL_CLOSED_PROJECTIVE_KNOWN_ROOT_RANKS_5_5_4_OFF_S21_D4_H4_H6_AND_COLLISIONS','fresh_affine_kernel_and_all_source_quotient_replay':True,'root_factors':[[str(a),str(b)]for a,b in factors],'required_additional_gates':{'D4':extra['D4'],'H4_H6':extra['H4_H6'],'three_pairwise_collision_determinants':deltas},'leading_coefficients_are_not_inverted':True,'maximal_minor_homogenization_degree':6,'known_root_factor_degree':4,'primitive_quotient_degree':2,'all_closed_pencil_ranks':[5,5,4],'all_closed_kernel_dimensions':[3,3,4],'projective_infinity_controls_only':controls,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'proof_logic':['Homogenize each affine-linear matrix entry to E(u,v)=v*E0+u*E1. Every six-minor is homogeneous of degree6 and equals its parameter content times the three homogeneous root factors with exponents1,1,2 times its degree2 primitive quotient.','The polynomial identities E(-b_i,a_i)*N_i=0 were freshly replayed in the affine verifier without inverting a_i. Generic column independence makes all larger minors polynomially zero,so upper rank bounds5,5,4 extend even when a_i=0.','Nonzero pairwise collision determinants imply each homogeneous root factor is nonzero and the three roots are distinct. The fresh global common-root exclusion and source-content units ensure a six-minor with exact local order1,1,2 at each root,including infinity.','A rank r six-row matrix has all maximal minors of local order at least6-r in either projective chart. Therefore lower ranks5,5,4 match the upper bounds. No root leading coefficient is inverted.'],'limits':['Chosen polynomial kernel frames can still lose rank;the result concerns intrinsic kernel dimensions.','Closed extension of positive marker or quadric identities remains necessary for full reflected AS exclusion. AS count4735 unchanged;full AS4 open.']}
    assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'projective uniform known-root rank mismatch'
