#!/usr/bin/env python3
"""Exact all28 maximal-minor identities for the fresh D4 pencil."""
import itertools,json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_pencil_minors';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'discovery.json').exists(),'do not repeat completed D4 minor stage'
    def expired(a,b):raise TimeoutError('600-second all28 D4 minor stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);raw=archive('research_inputs/first_I_D4_quadric_pencil_discovery.json.gz');qc=fmpq_mpoly_ctx.get(('k','u'));zc=fmpz_mpoly_ctx.get(('k','u'));E=[];scales=[]
    for row in raw['new_matrix_E6x8']:
        pols=[fmpq_mpoly(s,qc)for s in row];D=math.lcm(*(int(c.denominator)for p in pols for c in p.to_dict().values()));scales.append(D);E.append([zc.from_dict({e:int(c*D)for e,c in p.to_dict().items()})for p in pols])
    k,u=zc.gens();A=k**4+2*k**3-6*k*k+2*k+1;B=k**3+k;factors=[(k+1)*u-1,((k**3+3*k*k-k-3)*B-(k*k+k)*A)*u+(-k*k+1)*B+3*k*A,k*((k+1)*A-(8*k+4)*B)*u+(8*k-2)*B];primitive=[]
    for f in factors:
        coeff={}
        for(a,b),c in f.to_dict().items():coeff.setdefault(int(b),{})[(int(a),0)]=int(c)
        content=zc.constant(0)
        for d in coeff.values():content=content.gcd(zc.from_dict(d))
        assert content;primitive.append(f//content)
    product=primitive[0]*primitive[1]*primitive[2]**2;cache={};one=zc.constant(1);zero=zc.constant(0)
    def det(rows,cols):
        key=rows,cols
        if key in cache:return cache[key]
        if not rows:return one
        v=sum(((-1)**j*E[rows[0]][c]*det(rows[1:],cols[:j]+cols[j+1:])for j,c in enumerate(cols)),zero);cache[key]=v;return v
    records=[];zero_cols=[]
    for cols in itertools.combinations(range(8),6):
        value=det(tuple(range(6)),cols)
        if 0 not in cols or 1 not in cols:assert not value,'missing-marker determinant must vanish';zero_cols.append(list(cols));continue
        assert value;q,r=divmod(value,product);assert not r and q*product==value and int(q.degrees()[1])<=2;content=zc.constant(0)
        for h in range(3):content=content.gcd(zc.from_dict({(a,0):c for(a,b),c in q.to_dict().items()if b==h}))
        assert content;prim=q//content;records.append({'columns':list(cols),'quotient':str(q),'parameter_content':str(content),'primitive_quotient':str(prim)});print('D4_EXACT_PENCIL_MINOR',list(cols),'quotient_degrees',list(map(int,prim.degrees())),'seconds',time.monotonic()-start,flush=True)
    assert len(records)==15 and len(zero_cols)==13 and time.monotonic()-start<600;signal.alarm(0);report={'status':'EXACT_D4_ALL28_PENCIL_MINOR_IDENTITIES_REQUIRES_CLOSED_GATES','row_integer_scales':scales,'known_primitive_ratio_factors':list(map(str,primitive)),'known_ratio_product':str(product),'all13_missing_marker_maximal_minors_zero':zero_cols,'records':records};(scratch/'discovery.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
