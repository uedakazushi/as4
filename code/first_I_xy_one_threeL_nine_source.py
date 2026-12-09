"""Fresh nine-variable original necessary source after the proved threeL.

This is a new conditional quotient,not the old twelve-variable P*L
membership task.The t-power coordinate change is restored exactly.
"""
import functools,hashlib,itertools,json,math,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_univariate_fraction import UF


def source():
    start=time.monotonic();D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');Qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();zero,one=pc.constant(0),pc.constant(1);par=lambda s:fmpq_mpoly(s,pc).compose(one,one,t);L=[[par(c)for c in row]for row in D['linear_rows']];G=[[zero]*3 for _ in range(12)];G[0][0]=-one/2;G[2][0]=one/2;G[7][0]=one/4;G[2][1]=3*one/2;G[10][2]=one
    mm=lambda A,B:[[sum((a*B[k][j]for k,a in enumerate(row)),zero)for j in range(len(B[0]))]for row in A];assert mm(L,G)==[[one if i==j else zero for j in range(3)]for i in range(3)];free=[0,1,3,4,5,6,8,9,11];GL=mm(G,L);B=[[(one if i==j else zero)-GL[i][j]for j in free]for i in range(12)];assert all(not c for row in mm(L,B)for c in row)
    C=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(9))+('rho',));*z,rho=C.gens();cz,co=C.constant(0),C.constant(1);weights=[0,1,1,1,0,1,1,0,1];lift=lambda p:C.from_dict({(0,)*9+(int(m[2]),):c for m,c in p.to_dict().items()});images=[sum((lift(c)*rho**weights[j]*z[j]for j,c in enumerate(row)),cz)for row in B];old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));Q=[fmpq_mpoly(ss,old).compose(*images,co,co,rho)for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];CC=[[cz]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
        value=sum((lift(par(c))*v for c,v in zip(row,images)),cz);CC[i][j]=value;CC[j][i]=-value
    @functools.lru_cache(None)
    def pf(ix):
        if not ix:return co
        return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),cz)
    normalizers=[]
    def descend(p):
        if not p:normalizers.append({'zero':True});return {}
        raw=p.to_dict();assert len(raw)<=100000 and all(m[-1]<=100 for m in raw);parity={int(m[-1])%2 for m in raw};assert len(parity)==1;low=min(int(m[-1])for m in raw);den=math.lcm(*(int(c.denominator)for c in raw.values()));content=math.gcd(*(abs(int(c*den))for c in raw.values()));assert content;out={};restored={}
        for m,c in raw.items():
            power=(int(m[-1])-low)//2;mon=tuple(map(int,m[:9]));out.setdefault(mon,{})[power]=int(c*den)//content;restored[mon+(low+2*power,)]=c
        assert restored==raw;normalizers.append({'rho_power':low,'constant_denominator':str(den),'constant_content':str(content)})
        return {m:UF(fmpz_poly([row.get(j,0)for j in range(max(row)+1)]))for m,row in out.items()}
    quadrics=list(map(descend,Q));pfs=[descend(pf(ix))for ix in itertools.combinations(range(12),8)];P=descend(pf(tuple(range(6))));assert len(quadrics)==15 and len(pfs)==495 and all(sum(m)==2 for q in quadrics for m in q)and all(sum(m)==4 for q in pfs for m in q)
    encoded=lambda q:[[list(m),list(map(int,c.num.coeffs()))]for m,c in sorted(q.items())];literals=[encoded(q)for q in quadrics+pfs+[P]];digest=hashlib.sha256(json.dumps(literals,separators=(',',':')).encode()).hexdigest();print('THREE_L_NINE_FRESH_ORIGINAL_SOURCE',len(quadrics),len(pfs),'terms',sum(len(q)for q in quadrics+pfs),'seconds',time.monotonic()-start,flush=True);return quadrics,pfs,P,{'free_indices':free,'free_coordinate_weights':weights,'parameter':'tau=rho^2;v=B(rho)*diag(rho^weights)*z','source_normalizers':normalizers,'all_polynomial_threeL_split_and_phase_restorations_exact':True,'fresh_source_sha256':digest}
