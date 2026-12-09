"""Selected unit minors of regular low-open ideal presentations.

The input comes from the full primitive tensor, not a stored CAS matrix.
The caller combines these lower bounds with generic upper bounds and
Frobenius duality to spread the exact Koszul filtration to every fiber.
"""
from itertools import combinations

def verify_regular_presentation_ranks(K,F,R,p,qp,r,sp,L,B):
    assert all(not co.b for row in R for co in row)
    for co in[Rval.a for row in R for Rval in row]+[part for row in(p,qp,r,sp)for value in row for part in(value.a,value.b)]+[L]:
     pp=co.den
     while pp.total_degree()>0:
      g=pp.gcd(B);assert g.total_degree()>0,('Unexpectedinputdenominator',str(pp));pp=pp//g

    def mult_rows(point):return [[sum((point[k]*R[4*i+k][j]for k in range(4)),F.zero)for j in range(6)]for i in range(4)]
    def wedge(rows):
     out={():F.one}
     for row in rows:
      nxt={}
      for columns,co in out.items():
       for j,value in enumerate(row):
        if j in columns or not value:continue
        new=tuple(sorted(columns+(j,)));term=co*value
        if sum(k>j for k in columns)%2:term=-term
        nxt[new]=nxt.get(new,F.zero)+term
      out={cols:co for cols,co in nxt.items()if co}
     return out

    def extend(vol,row):
     return sum(((-1 if (5-j)%2 else 1)*co*row[j]for cols,co in vol.items()for j in range(6)if j not in cols),F.zero)

    pR=mult_rows(p);qR=mult_rows(qp);rR=mult_rows(r);sR=mult_rows(sp);aR=[R[4*j]for j in range(4)];bR=[R[4*j+1]for j in range(4)]

    records=[]
    def unit_minor(value):
     if not value:return False
     nn=value.norm()
     if not nn:return False
     poly=nn.real*nn.real+nn.imag*nn.imag
     for pp in [poly,nn.den]:
      while pp.total_degree()>0:
       common=pp.gcd(B)
       if common.total_degree()==0:return False
       pp=pp//common
     return True

    def choose_wedge(name,rows,rank):
     values=wedge(rows);assert len(rows)==rank
     for cols,value in values.items():
      if unit_minor(value):
       records.append({'case':name,'rank':rank,'rows':list(range(rank)),'columns':cols,'norm_unit_verified':True});print('UNIFORM_RANK_UNIT_MINOR_PASS',name,cols,flush=True);return
     raise AssertionError(('Noglobalunitminor',name))
    for name,point in [('p',p),('q',qp),('r',r),('s',sp)]:
     left=mult_rows(point)[:3];right=[[sum((point[k]*R[4*k+i][j]for k in range(4)),F.zero)for j in range(6)]for i in range(3)]
     choose_wedge(name+'_left',left,3);choose_wedge(name+'_right',right,3)
    aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero]
    for name,point,indices in [('a',aa,[1,2,3]),('b',bb,[0,2,3])]:
     left=mult_rows(point);right=[[sum((point[k]*R[4*k+i][j]for k in range(4)),F.zero)for j in range(6)]for i in range(4)]
     choose_wedge(name+'_left',[left[j]for j in indices],3);choose_wedge(name+'_right',[right[j]for j in indices],3)
    spaces={'M1':[p,bb],'M2':[aa,qp],'M3':[r,bb],'N1':[p,bb,aa],'N2':[aa,qp,r],'N3':[aa,qp,sp],'N4':[bb,r,sp],'V_from_N1':[p,bb,aa,qp]}
    for name,rows in spaces.items():choose_wedge(name+'_degree1',rows,len(rows))
    planes={'M1':pR[:3]+[bR[0],bR[2]],'M2':[aR[1],aR[2],aR[3],qR[0],qR[2]],'M3':rR[:3]+[bR[0],bR[2]]};volumes={name:wedge(rows)for name,rows in planes.items()}
    for name,rows in planes.items():choose_wedge(name+'_degree2',rows,5)
    for name,vol,extra in [('N1',volumes['M1'],aR),('N2',volumes['M2'],rR),('N3',volumes['M2'],sR),('N4',volumes['M3'],sR)]:
     found=False
     for idx,row in enumerate(extra):
      value=extend(vol,row)
      if unit_minor(value):records.append({'case':name+'_degree2','rank':6,'extra_row':idx,'norm_unit_verified':True});print('UNIFORM_RANK_UNIT_MINOR_PASS',name,idx,flush=True);found=True;break
     assert found,name
    return records
