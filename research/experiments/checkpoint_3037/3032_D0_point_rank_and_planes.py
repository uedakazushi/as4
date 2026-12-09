from pathlib import Path
p=Path('work/3017_boundary_point_linear_module.py').read_text();p=p.replace("for xq in [fmpq(-2),fmpq(2),fmpq(-5,2)]:", "for xq,eq in [(fmpq(4),fmpq(4)),(fmpq(6),fmpq(9)),(fmpq(1),fmpq(1,4)),(fmpq(-1),fmpq(1,4)),(fmpq(3),fmpq(9,4))]:")
p=p.replace("xx=int(xq.numerator)*pow(int(xq.denominator),-1,prime)%prime;inv={}","xx=int(xq.numerator)*pow(int(xq.denominator),-1,prime)%prime;ee=int(eq.numerator)*pow(int(eq.denominator),-1,prime)%prime;inv={}")
p=p.replace("pow(xx,int(m[-2]),prime))%prime","pow(xx,int(m[-2]),prime)*pow(ee,int(m[-1]),prime))%prime")
p=p.replace("rec={'point':[str(xq),'1']", "forms=[{3:1,5:-1},{1:1,10:-1,9:3-xx,11:2*(ee+xx)},{4:1,10:-1,9:2,11:xx+ee},{7:1,10:-1,9:-2,11:-3*xx}];members=[not any(sum(int(res[i,j])*c for i,c in form.items())%prime for j in range(res.ncols()))for form in forms];rec={'canonical_point':[str(xq),str(eq)],'known_model_P_linear_membership':members")
p=p.replace('3017_boundary_point_linear_module','3032_D0_point_rank_and_planes');Path('work/3032_D0_point_rank_and_planes_impl.py').write_text(p);exec(compile(p,'D0_point_tests','exec'))
