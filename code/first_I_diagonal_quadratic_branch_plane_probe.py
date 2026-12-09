"""Bounded exact plane/conic coordinate changes on the remaining diagonal branch.

h!=0,n=h+1+h^-1;replace old W with the original marker u.
600s/2GiB,degree100/100000terms/40000bits;no AS/exhaustion claim.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');C=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));G=fmpq_mpoly_ctx.get(('h','t','S','F','U'));h,t,S,F,U=G.gens();zero=G.constant(0);N=h*h+h+1;H=2*h*h+h+1
    def bound(p):
        data=p.to_dict();assert len(data)<=100000 and all(max(m)<=100 for m in data)
        assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in data.values());return p
    def sub(text,degree):
        out=zero
        for(hh,ss,ff,xx,yy,tt),co in fmpq_mpoly(text,C).to_dict().items():
            e=12+int(hh)-int(xx+yy);assert e>=0;out+=co*h**e*N**int(xx+yy)*t**int(tt)*S**int(ss)*F**int(ff)*U**(degree-int(ss+ff))
        return bound(out)
    den=sub(D['auxiliary_denominator'],0);nums=[sub(q,1)for q in D['auxiliary_numerators']];constant=lambda p:G.from_dict({m:c for m,c in p.to_dict().items()if not m[4]});coW=G.from_dict({m[:4]+(0,):c for m,c in nums[0].to_dict().items()if m[4]});assert all(m[4]<=1 for m in nums[0].to_dict());numerator=den*U-constant(nums[0]);chosen=None
    for k in range(7):
        candidate=numerator*h**k
        try:q=candidate//coW
        except ValueError:continue
        if q*coW==candidate:chosen=k,q;break
    assert chosen;k,WN=chosen;print('ORIGINAL_W_FROM_MARKER_U','h_den_power',k,'Wnumerator',str(WN),flush=True)
    def transform(p,degree):
        out=zero
        for m,c in p.to_dict().items():
            a=int(m[4]);assert a<=degree;out+=c*h**int(m[0])*t**int(m[1])*S**int(m[2])*F**int(m[3])*WN**a*h**(k*(degree-a))
        return bound(out)
    encode=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())];aux=[]
    for j,num in enumerate(nums):
        a=transform(num,1);b=h**k*den;g=a.gcd(b);a,b=a//g,b//g;assert a*g==transform(num,1)and b*g==h**k*den;print('NEW_MARKER_AUX',j,'remainingden',str(b.factor()),'terms',len(a.to_dict()),flush=True);aux.append({'num':encode(a),'den':encode(b)})
    conics=[]
    for j,text in enumerate(D['quadrics']):
        q=transform(sub(text,2),2);factors=q.factor();print('NEW_MARKER_CONIC',j,'content',str(factors[0]),'factors',[(str(p),e)for p,e in factors[1]if all(not any(m[2:])for m in p.to_dict())],'total_terms',len(q.to_dict()),flush=True);conics.append(encode(q))
    report={'status':'EXACT_DIAGONAL_QUADRATIC_BRANCH_MARKER_COORDINATE_PROBE_NO_CLOSED_AS_CLAIM','W_h_den_power':k,'W_numerator':encode(WN),'auxiliary_coordinates':aux,'transformed_original_conics_with_contents':conics};print('DONE',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();(ROOT/'work/first_I_diagonal_quadratic_marker_plane_probe.json').write_text(json.dumps(r,indent=2)+'\n')
