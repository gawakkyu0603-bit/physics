#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>
using namespace std;

struct Edge { int v,w,c; };
struct Tree {
    int L, leaf, num;
    vector<array<int,4>> adj;
    vector<int> deg, group;
    vector<Edge> edges;
    explicit Tree(const char* fn) {
        ifstream f(fn); int m; f>>L>>m; leaf=2*L*L+2; num=m+1;
        adj.resize(num); deg.assign(num,0);group.resize(leaf);
        for(int k=0;k<m;++k){int a,b;f>>a>>b;adj[a][deg[a]++]=b;adj[b][deg[b]++]=a;}
        for(int y=0;y<L;++y) for(int x=0;x<L;++x){
            int j=2*(L*y+x);edges.push_back({j,j+1,2});
            for(int d:{x+1<L?2:0,y+1<L?2*L:0}) if(d)
                for(int k:{0,1}) edges.push_back({j+k,j+d+(1-k),1});
        }
    }
    void mark(int v,int parent,int component) {
        if(v<leaf){group[v]=component;return;}
        for(int w:adj[v]) if(w!=parent) mark(w,v,component);
    }
    int cost(){
        int total=0;
        for(auto e:edges)total+=e.c;
        for(int v=leaf;v<num;++v)for(int w:adj[v])if(w>v){
            mark(v,w,0);mark(w,v,1);
            for(auto e:edges)if(group[e.v]!=group[e.w])total+=e.c;
        }
        return total;
    }
    void replace(int v,int old,int n){
        for(int k=0;k<deg[v];++k)if(adj[v][k]==old){adj[v][k]=n;return;}
        throw runtime_error("broken incidence");
    }
    void save(const char* fn){
        ofstream out(fn);out<<L<<" "<<num-1<<"\n";
        for(int v=0;v<num;++v) for(int k=0;k<deg[v];++k) if(v<adj[v][k])
            out<<v<<" "<<adj[v][k]<<"\n";
    }
};

