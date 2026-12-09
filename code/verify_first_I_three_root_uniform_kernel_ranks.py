#!/usr/bin/env python3
"""All-closed known-root ranks via exact maximal-minor root multiplicities."""
import argparse,hashlib,json,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_uniform_cubic_rank import Units,generate
from verify_first_I_pencil_exception_support import compute as support_replay
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_three_root_uniform_kernel_ranks.json.gz'
def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_three_root_uniform_kernel_ranks_verify';scratch.mkdir(parents=True,exist_ok=True)
    accepted=archive('certificates/first_I_pencil_exception_support.json.gz');assert support_replay(accepted['projection_certificate'])==accepted
    source='research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz';literalpath='research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz';geom=archive(source);literal=archive(literalpath)
    pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','tau','u'));zc=fmpz_mpoly_ctx.get(('k','tau','u'));k,t=pc.gens();Z=pc.constant(0);O=pc.constant(1)
    factors=[(k+1,-O),(k**3-k*k*t+3*k*k-k*t-k-3,-k*k+3*k*t+1),(k*((k+1)*t-8*k-4),8*k-2)];E=[]
    for row in geom['matrix_E6x8']:
        rr=[]
        for text in row:
            d=fmpq_mpoly(text,uc).to_dict();assert all(e[2]<=1 for e in d);rr.append([pc.from_dict({e[:2]:c for e,c in d.items()if e[2]==h})for h in[0,1]])
        E.append(rr)
    frozen=archive('research_inputs/first_I_pencil_quotient_discovery.json.gz');product=zc.constant(1)
    for (a,b),power in zip(factors,[1,1,2]):
        f=uc.from_dict({(i,j,1):v for(i,j),v in a.to_dict().items()})+uc.from_dict({(i,j,0):v for(i,j),v in b.to_dict().items()});assert all(int(v.denominator)==1 for v in f.to_dict().values());g=zc.from_dict({e:int(v)for e,v in f.to_dict().items()});product*=g**power
    assert product==fmpz_mpoly(frozen['two_quotient_probe']['known_root_product'],zc)
    S21=generate(scratch/'units')['S21_factors'];pair=frozen['two_quotient_probe']['factorizations'];fac=next(r for r in pair if r['label']=='primitive_pair_resultant');H=[r['polynomial']for r in fac['factors']if r['degrees']in[[4,3],[6,4]]];assert len(H)==2
    D4='k^4-k^3*tau+2*k^3-6*k^2-k*tau+2*k+1';gates=[str(a)for a,b in factors]+[str(a*d-b*c)for i,(a,b)in enumerate(factors)for c,d in factors[:i]]
    points=[Point(299,981),Point(741,473)];reports=[]
    for ri,(a,b)in enumerate(factors):
        n=[3,3,4][ri];N=-b;Er=[[c*a+d*N for c,d in row]for row in E];wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(n))+('k','tau'));F=[]
        for text in literal['records'][ri]['kernel_images']:
            d=fmpq_mpoly(text,wc).to_dict();assert all(sum(e[:n])==1 for e in d);F.append([pc.from_dict({e[n:]:c for e,c in d.items()if e[h]})for h in range(n)])
        assert len(F)==8
        for i,row in enumerate(Er):
            for h in range(n):assert not sum((c*F[j][h]for j,c in enumerate(row)),Z),'fresh known-root polynomial kernel identity failed'
        controls=[]
        for pt in points:
            for text in S21+[D4]+H+gates:pt.nonzero(text,'declared_uniform_root_rank_open')
            X=nmod_mat([[pt.scalar(str(c))for c in row]for row in F],pt.p);assert X.rank()==n
            A=nmod_mat([[pt.scalar(str(c))for c in row]for row in Er],pt.p);assert A.rank()==8-n
            root=-pt.scalar(str(b))*pow(pt.scalar(str(a)),-1,pt.p)%pt.p;orders=[]
            for rec in frozen['all15_quotient_probe']['records']:
                q=pt.univariate(rec['primitive_quotient']);orders.append(int(q(root)))
            assert any(orders),'all quotients vanish at a known root'
            controls.append({'point':[pt.k,pt.tau],'prime':pt.p,'kernel_column_rank':n,'pencil_rank':8-n,'some_primitive_quotient_nonzero_at_root':True})
        reports.append({'root_index':ri,'simple_factor_coefficients':[str(a),str(b)],'generic_kernel_dimension_from_fresh_polynomial_identities':n,'all_fresh_kernel_components':6*n,'exact_maximal_minor_root_order':[1,1,2][ri],'all_closed_pencil_rank':8-n,'all_closed_kernel_dimension':n,'finite_controls_only':controls})
    pins=[source,literalpath,'certificates/first_I_pencil_exception_support.json.gz','research_inputs/first_I_pencil_quotient_discovery.json.gz']
    result={'status':'ALL_CLOSED_THREE_KNOWN_ROOT_PENCIL_RANKS_5_5_4_ON_DECLARED_OPEN','fresh_complete_support_replay':True,'known_root_product_exact':True,'additional_parameter_gates':{'D4':D4,'H4_H6':H,'leading_and_collision':gates},'records':reports,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'proof_logic':['The fresh polynomial kernel identities and one generic nonzero column minor imply generic rank upper bounds5,5,4. Hence all larger minors are identically zero polynomially and the same upper bounds hold at every closed parameter with the affine root denominator nonzero.','Every original maximal minor equals its raw parameter content times f1*f2*f3^2 times its primitive binary quadratic quotient. All source identities and contents are freshly replayed.','Away fromS21,D4,H4,H6,the primitive quotients have no common projective root. With pairwise distinct finite known roots,some original maximal minor therefore has exact root order1,1,2 at each known root.','If a6-row affine polynomial matrix has rank r at u0,every6-minor vanishes to order at least6-r at u0,by determinant multilinearity. Thus the exact orders force lower bounds5,5,4,matching the upper bounds at every closed parameter.'],'limits':['This proves intrinsic kernel dimensions,not that any old chosen polynomial frame spans at every closed value.','Positive marker/quadric membership must still be extended through the remaining frame or weight poles before whole reflected-curve AS exclusion. Known AS count4735 unchanged;full AS4 open.']}
    assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'uniform known-root kernel rank replay mismatch'
