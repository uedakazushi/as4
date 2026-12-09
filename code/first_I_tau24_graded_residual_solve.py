#!/usr/bin/env python3
"""Solve the completed graded quotient with one33-square polynomial system.

No repeated Q2/Q3/Q4 discovery. Reuse the completed residuals,clear each
whole column once,and verify every integer coefficient in all62 rows.
The existing40-square backend is unchanged,180s native,600s this stage.
"""
import hashlib,json,os,signal,subprocess,time
from pathlib import Path
from flint import fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_tau24_A0_probe import ep,up,Z,ONE
from first_I_cyclotomic_closed_point_lift import pivots
from exact_parameter_fraction import RF,PC


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_tau24_graded_residual_solve';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped residual solve'
    def expired(a,b):raise TimeoutError('600-second residual solve stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    base=ROOT/'work/first_I_tau24_graded_linear';path=base/'all_original_residuals.json'
    inp=json.loads(path.read_text())
    def decode(q):return {tuple(m):RF.decode(c)for m,c in q}
    def clear(q):
        D=ONE
        for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
        n={m:up(c.num)*(D//up(c.den))for m,c in q.items()if c};g=Z
        for c in n.values():g=g.gcd(c)
        assert g
        return {m:c//g for m,c in n.items()},D,g
    try:
        cols=[];scales=[];ids=[]
        for r in inp['Pf']:
            q=decode(r['residual'])
            if not q:continue
            n,D,g=clear(q);cols.append(n);scales.append([D,g]);ids.append(r['source'])
        target,DT,gT=clear(decode(inp['target_residual']))
        mons=sorted(set(target).union(*(set(q)for q in cols)))
        found=None
        for p in[1009,1013,1019]:
            for kval in range(4,35):
                mat=nmod_mat([[int(q.get(m,Z)(kval))%p for q in cols]for m in mons],p);selected=pivots(mat)
                if not selected or len(selected)>40:continue
                sub=nmod_mat([[mat[i,j]for j in selected]for i in range(len(mons))],p);rows=pivots(sub.transpose())
                aug=nmod_mat([row+[int(target.get(m,Z)(kval))%p]for row,m in zip(mat.tolist(),mons)],p)
                if aug.rank()!=len(selected):continue
                found=p,kval,selected,rows;break
            if found:break
        assert found,'bounded residual row/column witness search'
        p,kval,selected,rows=found;n=len(selected)
        print('TAU24_RESIDUAL_SQUARE',n,'of',len(mons),'seconds',time.monotonic()-start,flush=True)
        def line(q):return str(len(q.coeffs()))+'  '+' '.join(map(str,q.coeffs()))+'\n'
        source=scratch/'input.txt';dest=scratch/'solution.txt'
        with source.open('w')as f:
            f.write(str(n)+'\n')
            for i in rows:
                for j in selected:f.write(line(cols[j].get(mons[i],Z)))
            for i in rows:f.write(line(target.get(mons[i],Z)))
        env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
        env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'solve'
        subprocess.run(['g++','-O2','-I/tmp/as4-singular/usr/include',str(ROOT/'code/univariate_polynomial_solve.cpp'),
                        lib,'-lgmp','-o',str(binary)],check=True,env=env,timeout=30)
        proc=subprocess.run([str(binary),str(source),str(dest)],check=True,env=env,capture_output=True,text=True,
                            timeout=min(180,600-(time.monotonic()-start)))
        (scratch/'native.out').write_text(proc.stdout+proc.stderr)
        def read(s):a=list(map(int,s.split()));assert a[0]==len(a)-1;return fmpz_poly(a[1:])
        lines=dest.read_text().splitlines();assert lines[0]=='1'and len(lines)==n+2
        D=read(lines[1]);Y=list(map(read,lines[2:]));assert D
        common=D
        for q in Y:common=common.gcd(q)
        D//=common;Y=[q//common for q in Y]
        print('TAU24_RESIDUAL_RECONSTRUCTED','den_degree',D.degree(),'weight_degrees',[q.degree()for q in Y],
              'seconds',time.monotonic()-start,flush=True)
        for m in mons:
            lhs=sum((y*cols[j].get(m,Z)for j,y in zip(selected,Y)),Z)
            rhs=D*target.get(m,Z);assert lhs==rhs,('heldout original residual row',m)
        physical=[]
        for j,y in zip(selected,Y):
            Dj,gj=scales[j];physical.append(RF(ep(y*Dj*gT),ep(D*gj*DT)).encode())
        report={'status':'EXACT_TAU24_GRADED_RESIDUAL_MEMBERSHIP_ALL_ROWS',
                'selected_original_Pf_sources':[ids[j]for j in selected],
                'residual_monomials':[list(m)for m in mons],
                'primitive_column_scales':[{'source':ids[j],'denominator':list(map(int,scales[j][0].coeffs())),
                                          'content':list(map(int,scales[j][1].coeffs()))}for j in selected],
                'primitive_target_scale':{'denominator':list(map(int,DT.coeffs())),'content':list(map(int,gT.coeffs()))},
                'common_solution_denominator':list(map(int,D.coeffs())),
                'primitive_solution_numerators':[list(map(int,y.coeffs()))for y in Y],
                'actual_original_residual_weights':physical,'all_residual_rows_exact':len(mons),
                'input_residual_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                'native_input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                'limits':['Combine with freshly replayed original polynomial reduction and positive graded-basis identities before adopting originalPA0 or genericAS exclusion.']}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:
        r={'status':'BOUNDED_RESIDUAL_SOLVE_STOP','error':repr(e),'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');signal.alarm(0)
        print(r['status'],repr(e),'seconds',r['seconds'],flush=True);return r


if __name__=='__main__':run()
