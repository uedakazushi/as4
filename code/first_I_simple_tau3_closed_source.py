"""Original tau3 coefficient geometry,with all three L imposed only later.

Builds from the already saved full original source and actual phase scalings.
No claim that the three L are necessary until the independent prefix quotient.
"""
import itertools,json,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_tau2_residual_lift import read_constant


def generate(parent=None):
    parent=ROOT/'work/first_I_simple_tau3_prefix'if parent is None else parent;spec=json.loads((parent/'source_spec.json').read_text());ns,nt,columns=read_constant(parent/'original.bin');assert(ns,nt)==(1665,3)
    names=tuple('v'+str(i)for i in range(12));old=fmpq_mpoly_ctx.get(names+('t',));base=fmpq_mpoly_ctx.get(names);V=base.gens();weights=spec['top_weights']
    def polynomial(key,quad=False):
        out={}
        for word,c in columns[key].items():
            m=[(word>>(4*i))&15 for i in range(12)];assert sum(m)==4
            if quad:m[0]-=2;assert min(m)>=0
            out[tuple(m)]=c
        return base.from_dict(out)
    def phase(text):
        q=fmpq_mpoly(text,old);data=[(m[:12],int(m[12])+sum(int(a)*weights[i]for i,a in enumerate(m[:12])),c)for m,c in q.to_dict().items()];assert data and len({e%2 for m,e,c in data})==1;low=min(e for m,e,c in data);out={}
        for m,e,c in data:out[m]=out.get(m,0)+c*(3**((e-low)//2))
        return base.from_dict(out),low
    P,pweight=phase(spec['original_P']);L=[];lweights=[];ratios=[]
    for i,text in enumerate(spec['original_threeL']):
        l,w=phase(text);L.append(l);lweights.append(w);actual=polynomial(1665+i);expected=P*l;assert actual and expected;DD=expected.to_dict();m=next(iter(DD));ratio=actual.to_dict()[m]/DD[m];assert ratio and actual==ratio*expected;ratios.append(str(ratio))
    M=fmpq_mat([[l.to_dict().get(tuple(int(i==j)for i in range(12)),0)for j in range(12)]for l in L]);R,rank=M.rref();assert rank==3;piv=[next(j for j in range(12)if R[i,j])for i in range(3)];free=[j for j in range(12)if j not in piv];assert 11 in free
    ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(9)));Z=ctx.gens();images=[ctx.constant(0)]*12
    for j,z in zip(free,Z):images[j]=z
    for i,p in enumerate(piv):images[p]=-sum((R[i,j]*images[j]for j in free),ctx.constant(0))
    assert all(not l.compose(*images)for l in L)
    Q=[polynomial(78*j,True).compose(*images)for j in range(15)];Pf=[polynomial(1170+j).compose(*images)for j in range(495)];P=P.compose(*images)
    return ctx,Q,Pf,P,{'tau':3,'original_threeL':list(map(str,L)),'actual_PL_target_ratios':ratios,'P_t_power_removed':pweight,'L_t_powers_removed':lweights,'kernel_free_original_coordinates':free,'original12_kernel_images':list(map(str,images)),'v11_coordinate':free.index(11)}


if __name__=='__main__':
    ctx,Q,Pf,P,meta=generate();work=ROOT/'work/first_I_simple_tau3_closed_source';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();report={'status':'ORIGINAL_TAU3_THREE_L_KERNEL_GEOMETRY_NOT_YET_NECESSITY','names':ctx.names(),'original_Q':list(map(str,Q)),'original_Pf':list(map(str,Pf)),'P':str(P),'metadata':meta};(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],meta,flush=True)
