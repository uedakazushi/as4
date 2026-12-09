#!/usr/bin/env python3
"""Exact necessary-source unit identities in four small closed L21 fields.

Uses actual rational tau in each number field. Whole600seconds,each
new30second/degree8/100000term lift is checked by full multiplication.
"""
import argparse,json,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_pencil_boundary_field import Field,fresh_quotients
from first_I_tau24_small_closed_pencils import Polys,gcd,divrem,rref_kernel,trim,native_lift


class NumberFieldPolys(Polys):
    def text(self,text,names,images):
        q=fmpq_mpoly(text,fmpq_mpoly_ctx.get(tuple(names)+('k','tau')));powers={};out={};tau=self.F.mul(self.F.A,self.F.inv(self.F.B))
        for e,c in q.to_dict().items():
            cf=self.F.mul((c*self.F.k**int(e[-2]))%self.F.G,self.F.power(tau,int(e[-1])));term=self.scalar(cf)
            for j,a in enumerate(e[:-2]):
                if a:
                    key=j,int(a)
                    if key not in powers:powers[key]=self.power(images[j],int(a))
                    term=self.mul(term,powers[key])
            out=self.add(out,term)
        return out


def run(additional_regular=False):
    start=time.monotonic();scratch=ROOT/('work/first_I_L21_small_closed_pencils_regular19'if additional_regular else'work/first_I_L21_small_closed_pencils');scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped L21 small-pencil stage'
    def expired(a,b):raise TimeoutError('600-second L21 small-pencil stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    control=archive('research_inputs/first_I_L21_closed_control_discovery.json.gz');geom,tab,fresh=fresh_quotients();spec=prepare(scratch/'raw');model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text());eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz');records=[]
    names8=('m0','m1')+tuple('s'+str(i)for i in range(6));oldf=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']
    for index in([19]if additional_regular else[i for i,q in enumerate(control['records'])if q['witness']['zero_critical_pencil_gates_exact']]):
        r=control['records'][index];F=Field(dict(r,tau_numerator=[-1,6,-1],tau_denominator=[0,1]));isD4=10 in r['witness']['zero_critical_pencil_gates_exact']
        if isD4:
            d4=archive('certificates/first_I_D4_closed_exclusion.json.gz')['certificate'];Etexts=d4['positive_pencil']['new_matrix_E6x8'];factor_texts=d4['pencil_minors']['known_primitive_ratio_factors'];qtexts=[q['quotient']for q in d4['pencil_minors']['records']]
            BG=fmpq_poly([0,1,0,1]);AG=fmpq_poly([1,2,-6,2,1]);assert not(F.mul(AG%F.G,F.B)-F.mul(F.A,BG%F.G))%F.G and BG%F.G
            for q in d4['positive_pencil']['source_quadric_scalings']:assert fmpq_poly(list(map(fmpq,q['polynomial_content'])))%F.G
        else:Etexts=geom['matrix_E6x8'];factor_texts=oldf;qtexts=[q['raw_integer_quotient']for q in tab['records']]
        def univ(text):
            p=fmpq_mpoly(text,F.qc);D=max(0,int(p.degrees()[1]));iv=F.inv(F.power(F.B,D));return trim([F.mul(c,iv)for c in F.homogeneous(text,D)])
        E=[[univ(s)for s in row]for row in Etexts];roots=[]
        def addroot(N,D,label):
            assert N or D
            N,D=(F.mul(N,F.inv(D)),F.one)if D else(F.one,F.zero)
            old=next((r for r in roots if r['N']==N and r['D']==D),None)
            if old:old['origins'].append(label)
            else:roots.append({'N':N,'D':D,'origins':[label]})
        for i,s in enumerate(factor_texts):f=univ(s);assert f and len(f)<=2;addroot(-f[0],f[1]if len(f)>1 else F.zero,'known_'+str(i))
        gg=[]
        for s in qtexts:gg=gcd(gg,univ(s),F)
        assert gg;extra=gg[:]
        for root in roots:
            if not root['D']:continue
            while len(extra)>1:
                q,rem=divrem(extra,[-root['N'],F.one],F)
                if rem:break
                extra=q
        assert len(extra)<=2,('nonlinear additional ratio field',index,len(extra)-1)
        if len(extra)==2:addroot(-extra[0],extra[1],'extra_maximal_minor_gcd')
        addroot(F.one,F.zero,'infinity');out={'field_index':index,'field_polynomial':r['field_polynomial'],'degree':r['degree'],'pencil':'D4_new'if isD4 else'original','quotient_gcd':[F.encode(c)for c in gg],'extra_factor':[F.encode(c)for c in extra],'roots':[]}
        for ri,root in enumerate(roots):
            N,D=root['N'],root['D'];Er=[[(F.mul(q[0],D)if q else F.zero)+(F.mul(q[1],N)if len(q)>1 else F.zero)for q in row]for row in E];frame,piv,free=rref_kernel(Er,F);n=len(free);marker=1 if D else 0;mp=next((j for j,c in enumerate(frame[marker])if c),None)
            rr={'N':F.encode(N),'D':F.encode(D),'origins':root['origins'],'pivot_columns':piv,'free_columns':free,'kernel':[[F.encode(c)for c in row]for row in frame]}
            if mp is None:rr['status']='EXACT_KERNEL_FORCES_REQUIRED_MARKER_ZERO'
            else:
                other=[j for j in range(n)if j!=mp];P=NumberFieldPolys(F,n);iv=F.inv(frame[marker][mp]);images=[]
                for i in range(8):
                    c=F.mul(frame[i][mp],iv);q=P.scalar(c)
                    for h,j in enumerate(other):
                        v=(frame[i][j]-F.mul(c,frame[marker][j]))%F.G
                        if v:q[tuple(int(a==h)for a in range(n))]=v
                    images.append(q)
                assert images[marker]==P.scalar(F.one)and(D or not images[1])
                Q=[P.text(s,names8,images)for s in geom['adapted_quadrics']];PP=P.text(geom['adapted_P'],names8,images);zz={tuple(int(j==n-1)for j in range(n)):F.one};I=[q for q in Q if q]+[P.add(P.mul(PP,zz),P.scalar(-F.one))]
                lift=native_lift(I,P,scratch/f'field{index}_root{ri}_QP',tuple('z'+str(j)for j in range(n)));Pf_indices=[]
                if lift['status']!='EXACT_AFFINE_UNIT_IDENTITY':
                    old8=[P.text(s,names8,images)for s in geom['original_eight_images']];old9=[P.text(s,tuple('u'+str(i)for i in range(8)),old8)for s in eight['images']];Pf_indices=list(range(15))
                    for j in Pf_indices:
                        pf=P.text(model['border_Phi'][j],tuple('w'+str(i)for i in range(9)),old9)
                        if pf:I.append(pf)
                    lift=native_lift(I,P,scratch/f'field{index}_root{ri}_all15Pf',tuple('z'+str(j)for j in range(n)))
                rr.update(status=lift['status'],marker_index=marker,marker_pivot=mp,variables=n,affine_images=[P.encode(q)for q in images],original_border_Pf_indices=Pf_indices,lift=lift)
            out['roots'].append(rr);(scratch/f'field{index}.json').write_text(json.dumps(out,indent=2)+'\n');print('L21_SMALL_CLOSED_ROOT',index,ri,rr['status'],'seconds',time.monotonic()-start,flush=True)
        records.append(out)
    signal.alarm(0);report={'status':'BOUNDED_L21_SMALL_PENCIL_DISCOVERY','records':records,'fresh_quotients':fresh,'fresh_original_source_sha256':spec['fresh_source_sha256'],'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--additional-regular',action='store_true');run(ap.parse_args().additional_regular)
