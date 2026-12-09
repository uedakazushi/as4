#!/usr/bin/env python3
"""Bounded unramified arithmetic projective degenerations of the sextic top.

One declared prime3793,Hensel precision16,at most6 roots,120s/2GiB.
Potential AS seeds remain discovery until full PBW/flat dual proof.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_arithmetic_AS_seed';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();field=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text())['records'][2];pc=fmpq_mpoly_ctx.get(('x',));polys=[]
    for text in field['source_metadata']['all_original12_top_polynomials']+[field['i_polynomial']]:
        D=fmpq_mpoly(text,pc).to_dict();polys.append([D.get((j,),fmpq(0))for j in range(6)])
    p=3793;precision=16;G=[54569318257,27869994632,3055631712,-47767296,124934144,-2310144,32768];derivative=[j*c for j,c in enumerate(G)][1:]
    def ev(poly,x,modulus):
        result=0
        for c in reversed(poly):result=(result*x+int(c))%modulus
        return result
    roots=[j for j in range(p)if ev(G,j,p)==0];assert len(roots)<=6;records=[]
    common=math.lcm(*(int(q.denominator)for poly in polys for q in poly));power=0;unit=common
    while unit%p==0:unit//=p;power+=1
    integers=[[int(q*common)for q in poly]for poly in polys];modulus=p**precision
    family=json.loads((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1]
    def scalar(q):return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
    for root in roots:
        assert ev(derivative,root,p);theta=root;scale=p
        for j in range(1,precision):
            correction=(-ev(G,theta,scale*p)//scale)*pow(ev(derivative,theta,p),-1,p)%p;theta+=scale*correction;scale*=p;assert ev(G,theta,scale)==0
        residues=[ev(q,theta,modulus)*pow(unit,-1,modulus)%modulus for q in integers]
        def valuation(q):
            if not q:return precision
            v=0
            while q%p==0:q//=p;v+=1
            return v
        smallest=min(valuation(q)for q in residues[:12]);assert smallest<precision
        values=[(q//p**smallest)%p for q in residues[:12]];assert any(values)
        assert valuation(residues[12])==power;ii=(residues[12]//p**power)%p;assert(ii*ii+1)%p==0
        C=[[0]*12 for j in range(12)]
        for(i,j),row in zip(itertools.combinations(range(12),2),family['global_kernel_numerator']):
            value=0
            for k,text in enumerate(row):
                for m,c in fmpq_mpoly(text,qc).to_dict().items():
                    exponent=int(m[2])+b[k]+fw[i]+fw[j];assert exponent%2==0;value+=scalar(c)*pow(2,exponent//2,p)*values[k]
            C[i][j]=value%p;C[j][i]=-value%p
        F=[[0]*16 for i in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,1),(13,1),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,2),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,2),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,1),(9,1)]]
        for i,row in enumerate(specs):
            for j,c in row:F[i][j]=scalar(fmpq(c))
        gw=[0,1,0,1]
        for i,(a,bb)in enumerate(itertools.combinations(range(4),2),6):F[i][4*a+bb]=ii*pow(2,(gw[a]+gw[bb]-fw[i])//2,p)%p;F[i][4*bb+a]=-F[i][4*a+bb]%p
        CM=nmod_mat(C,p);FM=nmod_mat(F,p);W=FM.transpose()*CM*FM;rank=CM.rank();symrank=nmod_mat(C[:6],p).rank();RR,rrank=W.rref();relations=[[int(RR[i,j])for j in range(16)]for i in range(rrank)]
        def flat13(left):
            if left:return nmod_mat([[int(W[4*a+u//16,u%16])for u in range(64)]for a in range(4)],p).rank()
            return nmod_mat([[int(W[u//4,4*(u%4)+a])for a in range(4)]for u in range(64)],p).rank()
        record={'prime':p,'simple_theta_residue':root,'hensel_precision':precision,'hensel_theta_residue':str(theta),'primitive_projective_scaling_valuation':smallest-power,'primitive_top':values,'i':ii,'original_C_rank':rank,'symmetric_relation_projection_rank':symrank,'commutator_dimension':rank-symrank,'tensor_flattening_ranks':[flat13(True),rrank,flat13(False)],'actual_relations':relations};records.append(record)
        print('ARITHMETIC_SEED',p,root,'valuation',smallest-power,'top',values,'ranks',record['tensor_flattening_ranks'],'c',rank-symrank,flush=True)
    report={'status':'UNRAMIFIED_ARITHMETIC_PROJECTIVE_SEED_DISCOVERY','records':records,'seconds':time.monotonic()-begin,'limits':['AS at a special seed and finite flat quadratic dual must still be proved.','No AS lift is inferred from finite low-degree dimensions.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
