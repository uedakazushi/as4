#!/usr/bin/env python3
"""Exact four pencil-gate coefficient fields;AS status is separate."""
import argparse,concurrent.futures as cf,hashlib,json,math,os,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly,fmpz_mpoly_ctx,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_C4_resultants import run as resultants
from first_I_unit_lift_probe import generate

def compute(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'cofactor';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    raw=archive('research_inputs/first_I_pencil_gate_points_discovery.json');ctx=fmpz_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1]);Z=fmpz_poly([]);units=generate(scratch/'units')['S21_factors'];jobs=[]
    for r in raw['records']:
        assert all(q['polynomial']in[[0,1],[1,1],[-1,1]]for q in r['factors']if q['degree']==1),'additional rational fibre must be retained separately'
        fs=[q for q in r['factors']if q['degree']>1];assert len(fs)==1;g=fmpz_poly(fs[0]['polynomial']);assert g.degree()=={('H4',15):59,('H4',38):154,('H6',15):56,('H6',38):141}[r['label'],r['curve']];F=fmpz_mpoly(r['F_reflected'],ctx);H=fmpz_mpoly(r['H'],ctx);m,n=int(F.degrees()[1]),int(H.degrees()[1]);N=m+n;assert N in[10,11,18,19]
        exact=F.resultant(H,'tau');assert all(not b for a,b in exact.to_dict());R=fmpz_poly([int(exact.to_dict().get((i,0),0))for i in range(int(exact.degrees()[0])+1)]);cc,ff=R.factor();assert list(map(int,R.coeffs()))==r['resultant']and int(cc)==int(r['content']);assert [(list(map(int,h.coeffs())),int(e))for h,e in ff]==[(q['polynomial'],q['exponent'])for q in r['factors']]
        for P in[F,H]:
            dt=int(P.degrees()[1]);lead=sum((int(c)*x**int(a)for(a,b),c in P.to_dict().items()if b==dt),Z);assert lead.gcd(g).degree()==0
        entries=[]
        for P,count in[(F,n),(H,m)]:
            for shift in range(count):
                row=(0 if P==F else n)+shift
                entries.extend((row,int(b)+shift,int(a),int(c))for(a,b),c in P.to_dict().items())
        found=None
        for prime in[1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,e in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
            for k in roots:
                S=nmod_mat(N,N,prime)
                for i,j,a,c in entries:S[i,j]=(int(S[i,j])+c*pow(k,a,prime))%prime
                right,dim=S.nullspace();left,ldim=S.transpose().nullspace()
                if dim!=1 or ldim!=1 or not right[0,0]:continue
                t=int(right[1,0])*pow(int(right[0,0]),-1,prime)%prime;p=Point(k,t,prime);op=Point(pow(k,-1,prime),t,prime)
                if not all(p.scalar(u)and op.scalar(u)for u in units):continue
                found={'prime':prime,'k':k,'tau':t,'adjugate_column':next(i for i in range(N)if left[i,0])};break
            if found:break
        assert found,'finite pencil witness budget';native=scratch/f'cofactor_{r["label"]}_F{r["curve"]}';native.mkdir(exist_ok=True);(native/'input.txt').write_text(f'{N} {found["adjugate_column"]} {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries));jobs.append((r,g,found,native));print('PENCIL_GATE_SYLVESTER_INPUT',r['curve'],g.degree(),found,'seconds',time.monotonic()-start,flush=True)
    def native(job):
        directory=job[3];p=subprocess.run([str(binary),str(directory)],capture_output=True,text=True,check=True,timeout=630,env=env);(directory/'replay.out').write_text(p.stdout+p.stderr);return p.stdout
    with cf.ThreadPoolExecutor(max_workers=2)as pool:outputs=list(pool.map(native,jobs))
    records=[]
    for(r,g,w,directory),out in zip(jobs,outputs):
        assert time.monotonic()-start<900,'900-second four-field enumeration budget';co=[]
        for line in(directory/'cofactors.txt').read_text().splitlines():v=list(map(int,line.split()));assert v[0]==len(v)-1;co.append(fmpz_poly(v[1:]))
        assert len(co)==2;rawB,rawA=co;assert rawB.gcd(g).degree()==0;common=rawA.gcd(rawB);assert common.gcd(g).degree()==0;A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0;prime,k,t=w['prime'],w['k'],w['tau'];assert int(g(k))%prime==0 and int(B(k))%prime and(int(A(k))-t*int(B(k)))%prime==0
        lines=(directory/'input.txt').read_text().splitlines();N,col,nnz=map(int,lines[0].split());S=nmod_mat(N,N,prime)
        for line in lines[1:]:i,j,a,c=map(int,line.split());S[i,j]=(int(S[i,j])+c*pow(k,a,prime))%prime
        assert S.rank()==N-1
        for basis,q in enumerate(co):
            det=int(nmod_mat([[S[i,j]for j in range(N)if j!=basis]for i in range(N)if i!=col],prime).det());assert int(q(k))%prime==((-1)**(col+basis)*det)%prime
        direct=[]
        for label in['F_reflected','H']:
            f=fmpz_mpoly(r[label],ctx);D=int(f.degrees()[1]);aa=[A**j for j in range(D+1)];bb=[B**j for j in range(D+1)];ab=[aa[j]*bb[D-j]for j in range(D+1)];cc=[Z for j in range(D+1)]
            for(a,b),c in f.to_dict().items():cc[int(b)]+=int(c)*x**int(a)
            cleared=sum((cc[j]*ab[j]for j in range(D+1)),Z);assert cleared.degree()<=24000 and max((abs(int(c)).bit_length()for c in cleared.coeffs()),default=0)<=40000,'finite pencil direct-equation gates';q,rem=divmod(cleared,g);assert not rem and q*g==cleared;direct.append(cleared.degree())
        p=Point(k,t,prime);op=Point(pow(k,-1,prime),t,prime)
        for u in units:p.nonzero(u,'pencil_reflected_S21');op.nonzero(u,'pencil_original_S21')
        bad=(int(A(k))+1)*pow(int(B(k)),-1,prime)%prime;assert any(sum(int(c)*pow(k,int(a),prime)*pow(bad,int(b),prime)for(a,b),c in fmpz_mpoly(r[label],ctx).to_dict().items())%prime for label in['F_reflected','H'])
        records.append({'gate':r['label'],'curve':r['curve'],'field_degree':g.degree(),'field_polynomial':list(map(int,g.coeffs())),'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
                        'raw_resultant':r['resultant'],'content':r['content'],'factors':r['factors'],'sylvester_size':N,'cofactor_input_sha256':hashlib.sha256((directory/'input.txt').read_bytes()).hexdigest(),'raw_cofactor_unit':True,'both_cofactors_independent_modular_determinants':True,'direct_original_cleared_degrees':direct,'all_embeddings_both_S21':True,'changed_tau_numerator_rejected':True,
                        'witness':{'prime':prime,'reflected_point':[k,t],'original_point':[op.k,t]}});print('EXACT_PENCIL_GATE_FIELD',g.degree(),'seconds',time.monotonic()-start,flush=True)
    assert sum(r['field_degree']for r in records)==410 and time.monotonic()-start<900
    return {'status':'ALL410_PENCIL_PAIR_RESULTANT_GATE_INTERSECTIONS_ENUMERATED_NOT_AS_CLASSIFIED','records':records,'source_point_discovery_sha256':hashlib.sha256((ROOT/'research_inputs/first_I_pencil_gate_points_discovery.json').read_bytes()).hexdigest(),'limits':['This enumeration does not prove AS exclusion.','Native matrix<=32,k-degree<=40,coefficient512bit,and600-second bounds are retained.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();scratch=ROOT/'work/first_I_pencil_gate_intersections_verify';r=compute(scratch);path=ROOT/'research_inputs/first_I_pencil_gate_intersections.json'
    if a.generate:assert not path.exists(),'do not replace fixed input';path.write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(str(path.relative_to(ROOT))),'pencil-gate all-intersection replay mismatch'
    (scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
