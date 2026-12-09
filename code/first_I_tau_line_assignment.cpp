// Sparse minimum-cost assignments give verifiable determinant degree bounds.
// Exact integer graph arithmetic;120s,2GiB,1m directed graph edges.
#include <algorithm>
#include <fstream>
#include <iostream>
#include <queue>
#include <vector>
#include <limits>
#include <stdexcept>
#include <unistd.h>
#include <sys/resource.h>
struct Edge{int to,rev,cap,cost;};
using Graph=std::vector<std::vector<Edge>>;
void add(Graph&g,int a,int b,int cap,int cost){int x=g[a].size(),y=g[b].size();g[a].push_back({b,y,cap,cost});g[b].push_back({a,x,0,-cost});}
struct Cell{int row,col,lo,hi;};
int main(int argc,char**argv){try{
 if(argc!=3)return 2;alarm(120);struct rlimit lim={2ULL<<30,2ULL<<30};if(setrlimit(RLIMIT_AS,&lim))return 3;
 std::ifstream in(argv[1]);int n,m;in>>n>>m;if(n<1||n>1132||m<1||2*m+4*n>1000000)return 4;
 std::vector<Cell>cells(m);std::vector<int>degrees(n,0);
 for(auto&c:cells){in>>c.row>>c.col>>c.lo>>c.hi;if(!in||c.row<0||c.row>=n||c.col<0||c.col>=n||c.lo<0||c.hi<c.lo||c.hi>100)return 5;degrees[c.col]=std::max(degrees[c.col],c.hi);}
 std::ofstream out(argv[2]);
 for(int mode=0;mode<2;mode++){
  int S=2*n,T=S+1,N=T+1;Graph g(N);for(int i=0;i<n;i++){add(g,S,i,1,0);add(g,n+i,T,1,0);}
  for(auto c:cells)add(g,c.row,n+c.col,n,mode?degrees[c.col]-c.hi:c.lo);
  const long INF=std::numeric_limits<long>::max()/4;std::vector<long>p(N,0);long objective=0;
  for(int step=0;step<n;step++){
   std::vector<long>d(N,INF);std::vector<int>pv(N,-1),pe(N,-1);d[S]=0;using Item=std::pair<long,int>;std::priority_queue<Item,std::vector<Item>,std::greater<Item>>q;q.push({0,S});
   while(!q.empty()){
    auto[dist,a]=q.top();q.pop();if(dist!=d[a])continue;
    for(int e=0;e<(int)g[a].size();e++){auto&b=g[a][e];if(!b.cap)continue;long cost=b.cost+p[a]-p[b.to];if(cost<0)throw std::runtime_error("negative reduced cost");long nd=dist+cost;if(nd<d[b.to]){d[b.to]=nd;pv[b.to]=a;pe[b.to]=e;q.push({nd,b.to});}}
   }
   if(d[T]==INF)throw std::runtime_error("no perfect assignment");long top=0;for(auto v:d)if(v!=INF)top=std::max(top,v);for(int v=0;v<N;v++)p[v]+=d[v]==INF?top:d[v];
   for(int v=T;v!=S;v=pv[v]){auto&e=g[pv[v]][pe[v]];objective+=e.cost;e.cap--;g[v][e.rev].cap++;}
   if((step+1)%200==0)std::cout<<"ASSIGNMENT "<<mode<<" "<<step+1<<" objective "<<objective<<std::endl;
  }
  out<<mode<<" "<<n<<" "<<objective<<"\n";
  for(int i=0;i<n;i++){
   int match=-1;for(auto&e:g[i])if(e.to>=n&&e.to<2*n&&e.cap==n-1){if(match>=0)throw std::runtime_error("duplicate matching");match=e.to-n;}
   if(match<0)throw std::runtime_error("missing matching");out<<match<<" "<<-p[i]<<" "<<p[n+i]<<"\n";
  }
  long dual=0;for(int i=0;i<n;i++)dual+=-p[i]+p[n+i];if(dual!=objective)throw std::runtime_error("duality gap");
  for(auto c:cells)if(-p[c.row]+p[n+c.col]>(mode?degrees[c.col]-c.hi:c.lo))throw std::runtime_error("bad dual");
  std::cout<<"EXACT_ASSIGNMENT_PRIMAL_DUAL "<<mode<<" cost "<<objective<<std::endl;
 }
 out.close();return out?0:6;
}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
