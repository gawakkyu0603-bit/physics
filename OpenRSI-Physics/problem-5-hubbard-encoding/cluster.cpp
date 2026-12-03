#include "routing.hpp"
#include <functional>

// Contract a connected set of k degree-four vertices. All 2k+2 incident
// components are terminals. Optimize every way to reconnect these terminals.
int main(int argc,char**argv){
    if(argc!=6)return 1;
    Tree t(argv[1]); int seed=stoi(argv[3]),steps=stoi(argv[4]),k=stoi(argv[5]);
    if(k<2 || k>6)return 1;
    mt19937_64 rng(seed);int current=t.cost(),best=current;
    const int m=2*k+1, N=1<<m,full=N-1;
    vector<int> cost(N),two(N),cut(N),split(N),split2(N);
    vector<vector<pair<int,int>>> ends(N);
    // Each even subproblem is an unordered pair of odd children. Each odd
    // subproblem can designate any one of its three children as the first.
    for(int s=1;s<N;++s)for(int a=(s-1)&s;a;a=(a-1)&s){
        int b=s^a;
        if((a&-a)!=(s&-s) && !(__builtin_popcount(s)&1))continue;
        if(__builtin_popcount(a)%2 && (__builtin_popcount(b)%2)!=(__builtin_popcount(s)%2))
            ends[s].push_back({a,b});
    }
    for(int step=0;step<steps;++step) {
        vector<int> nodes={t.leaf+int(rng()%(t.num-t.leaf))};
        while(int(nodes.size())<k){
            vector<int> next;
            for(int v:nodes)for(int w:t.adj[v])if(w>=t.leaf &&
                 find(nodes.begin(),nodes.end(),w)==nodes.end())next.push_back(w);
            if(next.empty())return 2;
            nodes.push_back(next[rng()%next.size()]);
        }
        vector<pair<int,int>> terminal;
        for(int v:nodes)for(int w:t.adj[v])if(find(nodes.begin(),nodes.end(),w)==nodes.end())
            terminal.push_back({v,w});
        shuffle(terminal.begin(),terminal.end(),rng);
        for(int j=0;j<=m;++j)t.mark(terminal[j].second,terminal[j].first,j);
        int mat[15][15]={},deg[15]={};
        for(auto e:t.edges){
            int a=t.group[e.v],b=t.group[e.w];
            if(a!=b){mat[a][b]+=e.c;mat[b][a]+=e.c;deg[a]+=e.c;deg[b]+=e.c;}
        }
        int before=0;
        for(int s=1;s<N;++s){
            int low=__builtin_ctz(s),r=s&(s-1);
            int c=cut[r]+deg[low];
            for(int q=r;q;q&=q-1)c-=2*mat[low][__builtin_ctz(q)];
            cut[s]=c;
            if(!r){cost[s]=0;continue;}
            int val=1<<28,idx=0;
            bool odd=__builtin_popcount(s)&1;
            for(auto [a,b]:ends[s]){
                int newval=cost[a]+(odd?two[b]:cost[b]);
                if(newval<val){val=newval;idx=a;}
            }
            if(odd){cost[s]=val+(s==full?0:c);split[s]=idx;}
            else{two[s]=val;split2[s]=idx;}
        }
        function<int(int,int)> old=[&](int v,int parent){
            int subset=0;
            for(int w:t.adj[v]) if(w!=parent){
                auto it=find_if(terminal.begin(),terminal.end(),[&](auto p){return p.second==w;});
                if(it!=terminal.end())subset|=1<<(it-terminal.begin());
                else subset|=old(w,v);
            }
            if(subset!=full)before+=cut[subset];
            return subset;
        };
        int original=old(terminal[m].first,terminal[m].second);
        if(original!=full || cost[full]>before)throw runtime_error("bad contraction");
        int used=0;
        auto attach=[&](int v,int w){t.adj[v][t.deg[v]++]=w;};
        for(int v:nodes)t.deg[v]=0;
        function<int(int,int)> rebuild=[&](int mask,int pa){
            if((mask&(mask-1))==0){
                auto [oldpar,w]=terminal[__builtin_ctz(mask)];
                t.replace(w,oldpar,pa);return w;
            }
            int v=nodes[used++];attach(v,pa);
            int a=split[mask],b=split2[mask^a],c=mask^a^b;
            for(int part:{a,b,c}){int w=rebuild(part,v);attach(v,w);}
            return v;
        };
        int root=rebuild(full,terminal[m].second);
        t.replace(terminal[m].second,terminal[m].first,root);
        current+=cost[full]-before;
        if(current<best){best=current;if(t.cost()!=best)throw runtime_error("reconnection cost");
            cout<<step<<" "<<2*best<<"\n"<<flush;t.save(argv[2]);}
    }
    t.save(argv[2]);cerr<<"best "<<2*best<<"\n";
}
