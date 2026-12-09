#!/usr/bin/env python3
"""Bounded finite-field DISCOVERY of positive quartic frames at C4 reciprocal cells.
No characteristic-zero identity, A0 implication, or AS exclusion follows here.
"""
import hashlib,json,signal,time
from flint import fmpz_mpoly,nmod_poly,nmod_mat,fmpz_poly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_double_cubic_generic_exclusion import Division
from first_I_graph_positive_quartic_basis import table


def run():
    start=time.monotonic();work=ROOT/'work/first_I_C4_specific_frame_probe';work.mkdir(exist_ok=True)
    assert not(work/'report.json').exists(),'preserve previous bounded discovery'
    def expired(a,b):raise TimeoutError('600-second finite discovery cap')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    result={'status':'FINITE_DISCOVERY_ONLY','attempts':[]}
    try:
        atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');factors=atlas['finite_residual_factored_polynomial'];H=fmpz_mpoly(factors[27],PC)
        rs=[a['reciprocal_primitive_factor']for a in atlas['primitive_reciprocal_factors']if a['polynomial']==factors[27]];assert len(rs)==1;R=fmpz_mpoly(rs[0],PC)
        elim=json.loads((ROOT/'work/first_I_E_pair_27_27/resultant.json').read_text());major=[r for r in elim['factors']if r['degree']>2];assert major
        candidate=archive('research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz');E=Division(candidate);literal=archive('research/experiments/checkpoint_6064/6063_four_quartic_membership_state.json.gz')
        template=table(E.G[:37],4,E.key);mons,where,steps=template;standard=[m for m,s in zip(mons,steps)if s is None];assert len(standard)==66;piv=[standard.index(m)for m in E.LM[37:]]
        def fibre(poly,k,p):
            out=[0]*(int(poly.degrees()[1])+1)
            for(a,b),c in poly.to_dict().items():out[b]=(out[b]+int(c)*pow(k,a,p))%p
            return nmod_poly(out,p)
        # Only nonzero modular evaluations prove possible characteristic-zero units.
        for p in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061]:
            for field in major:
                gp=nmod_poly(field['field_polynomial'],p)
                for k,_ in gp.roots():
                    k=int(k);taupoly=fibre(H,k,p).gcd(fibre(R,k,p))
                    if taupoly.degree()!=1:continue
                    tau=-int(taupoly[0])*pow(int(taupoly[1]),-1,p)%p;pt=Point(k,tau,p)
                    try:
                        # All other residual factors must be units in this field.
                        for j,f in enumerate(factors):
                            if j!=27:pt.nonzero(f,'other_factor_'+str(j))
                        for a in atlas['primitive_reciprocal_factors']:
                            if a['polynomial']!=factors[27]:pt.nonzero(a['reciprocal_primitive_factor'],'other_reflected_factor')
                        G=[{m:pt.fraction(c.encode(),'G_regular')for m,c in q.items()}for q in E.G]
                        C=[[pt.fraction(c,'literal_C_regular')for c in rec['quartic_coefficients']]for rec in literal['completed_relations']]
                        for rec in literal['completed_relations']:
                            for j,shift,c in rec['lower_generator_coefficients']:pt.fraction(c,'literal_lower_regular')
                    except AssertionError as ex:
                        result['attempts'].append({'point':[p,k,tau],'rejected_pole':str(ex)[:160]});continue
                    rank=int(nmod_mat(C,p).rank());assert rank<4
                    print('C4_FINITE_REGULAR_POINT',p,k,tau,'field',field['degree'],'old_rank',rank,flush=True)
                    T=table(G[:37],4,E.key)
                    def rem(q):
                        vals=[q.get(m,0)for m in mons]
                        for i,step in enumerate(T[2]):
                            c=vals[i]
                            if not c or step is None:continue
                            vals[i]=0
                            for at,b in step[2]:vals[at]=(vals[at]-c*b)%p
                        return [vals[where[m]]for m in standard]
                    pairs=[]
                    for i in range(37):
                        for j in range(i):
                            lcm=tuple(max(a,b)for a,b in zip(E.LM[i],E.LM[j]))
                            if sum(lcm)==4 and any(min(a,b)for a,b in zip(E.LM[i],E.LM[j])):pairs.append((i,j,lcm))
                    pairs.sort(key=lambda a:(len(G[a[0]])+len(G[a[1]]),a[:2]))
                    new=[];outside=[];tested=[];rows=C[:]
                    for i,j,lcm in pairs:
                        q={}
                        for h,sgn in [(i,1),(j,-1)]:
                            shift=tuple(a-b for a,b in zip(lcm,E.LM[h]))
                            for m,c in G[h].items():
                                at=tuple(a+b for a,b in zip(m,shift));q[at]=(q.get(at,0)+sgn*c)%p
                        rr=rem(q);coeff=[rr[z]for z in piv]
                        residual=[(v-sum(coeff[a]*G[37+a].get(m,0)for a in range(4)))%p for m,v in zip(standard,rr)]
                        tested.append([i,j])
                        if any(residual):outside.append({'pair':[i,j],'first_nonzero':next([n,v]for n,v in enumerate(residual)if v)});continue
                        ranknew=int(nmod_mat(rows+[coeff],p).rank())
                        if ranknew>rank:
                            new.append({'pair':[i,j],'four_RREF_coefficients':coeff,'rank_after':ranknew});rows.append(coeff);rank=ranknew
                        if rank==4:break
                    result.update(point=[p,k,tau],field_polynomial=field['field_polynomial'],field_degree=field['degree'],old_C_rank=int(nmod_mat(C,p).rank()),old_C_rows=C,selected_positive_pairs=new,tested_pairs=tested,outside_candidate_span=outside,augmented_rank=rank)
                    result['status']='FINITE_FRAME_DISCOVERED_NO_CHAR0_CLAIM'if rank==4 else'FINITE_FRAME_NOT_FOUND'
                    print(result['status'],'selected',new,'outside',len(outside),'seconds',time.monotonic()-start,flush=True);return result
        result['status']='NO_GOOD_FINITE_POINT_FOUND';return result
    finally:
        signal.alarm(0);result['seconds']=time.monotonic()-start
        result['limits']=['Finite discovery only; no generic S identity, field-wide regularity, PA0 extension or AS exclusion has been proved.']
        (work/'report.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':run()
