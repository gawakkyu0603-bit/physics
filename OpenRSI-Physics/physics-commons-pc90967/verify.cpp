// SPDX-License-Identifier: Apache-2.0
// PC-90967. Dyadic interval certificate. No floating point.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std;
using boost::multiprecision::cpp_int;
using Z=__int128_t;
using I=int64_t;
constexpr I Q=I(1)<<46;
constexpr int K=128, M=514;
using Vec=array<I,M>;
struct State { Vec a{},b{}; I lo=Q,hi=Q; };
struct Step {
    array<I,K+1> weight{};
    I deficit=Q, elo,ehi;
};
I floorq(Z a) { if(a<0 || a>=Z(Q)*Q*8) throw logic_error("range"); return I(a/Q); }
I ceilq(Z a) { return floorq(a+Q-1); }
struct Proof {
    int m,L;
    long long cells=0,trials=0;
    int depth=0;
    array<Step,18> table{};
    explicit Proof(int size):m(size),L(m*m/4) {}
    int rate(int j) const {return j*(m-j);}
    // Time step dt = 1 / (8*2^d*(m-1)).
    const Step& step(int d) {
        Step& c=table.at(d);
        if(c.weight[0]) return c;
        I D=(I(8)<<d)*(m-1);
        if(L>=17*D) throw logic_error("Poisson range");
        cpp_int base=1;
        for(int k=1;k<=K;k++) base*=k*D;
        cpp_int term=base,total=term,u=base,v=base;
        array<cpp_int,K+1> terms;
        terms[0]=base;
        for(int k=1;k<=K;k++) {
            term=term*L/(k*D); total+=term; terms[k]=term;
            u/=k*D; v+=u;
        }
        for(int k=0;k<=K;k++) {
            c.weight[k]=I(Q*terms[k]/(total+term));
            c.deficit-=c.weight[k];
        }
        if(!c.weight[0] || c.deficit<0) throw logic_error("weights");
        c.elo=I(Q*v/base); c.ehi=I((Q*(v+u)+base-1)/base);
        return c;
    }
    State advance(const State& s,int d) {
        const Step& c=step(d);
        State r;
        Vec a=s.a,b=s.b;
        array<Z,M> lo{},hi{};
        for(int k=0;k<=K;k++) {
            if(c.weight[k]==0 && k>32) break;
            for(int j=m;j>=1;j--) {
                lo[j]+=Z(c.weight[k])*a[j]; hi[j]+=Z(c.weight[k])*b[j];
                I h=rate(j-1);
                a[j]=I((Z(h)*a[j-1]+Z(L-h)*a[j])/L);
                b[j]=I((Z(h)*b[j-1]+Z(L-h)*b[j]+L-1)/L);
            }
        }
        for(int j=1;j<=m;j++){
            r.a[j]=floorq(lo[j]); r.b[j]=min(Q,ceilq(hi[j])+c.deficit);
        }
        r.a[1]=r.b[1]=Q;
        r.lo=floorq(Z(s.lo)*c.elo); r.hi=ceilq(Z(s.hi)*c.ehi);
        return r;
    }
    // B=t-sum F_{j+1}/lambda_j, increasing. Time endpoints in units 1/(2^20*(m-1)).
    pair<I,I> integral(const State& s,I tick) {
        I div=I(1<<20)*(m-1);
        I a=I(Z(tick)*Q/div),b=a+1;
        for(int j=1;j<m;j++) {
            a-=(s.b[j+1]+rate(j)-1)/rate(j);
            b-=s.a[j+1]/rate(j);
        }
        if(b<0) throw logic_error("B");
        return {max(I(0),a),b};
    }
    bool check(const State& l,const State& r,I x,I y) {
        Vec ul{},uh{},sl{},sh{};
        for(int j=1;j<=m;j++) {
            sl[j]=j*l.a[j]; sh[j]=j*r.b[j];
            if(j<m){
                ul[j]=j*l.a[j+1]/(m-j);
                uh[j]=(j*r.b[j+1]+m-j-1)/(m-j);
            }
        }
        // Keep m^2 B and its products in the wider type.
        Z bl=Z(m)*m*integral(l,x).first, bh=Z(m)*m*integral(r,y).second;
        // Bounds for S/p and U/p. Skip a leading p, common to both.
        auto positive=[&](I p,bool upper) {
            Z S=0,U=0;
            I a=Q,b=Q;
            for(int j=1;j<=m;j++) {
                S+=upper ? (Z(b)*sh[j]+Q-1)/Q : Z(a)*sl[j]/Q;
                Z u=(j==m ? (upper?bl:bh) : (upper?ul[j]:uh[j]));
                U+=upper ? Z(a)*u/Q : (Z(b)*u+Q-1)/Q;
                a=I(Z(a)*p/Q); b=I((Z(b)*p+Q-1)/Q);
            }
            I E=(upper?r.hi:l.lo)-Q;
            Z v=Z(E)*(Q-p);
            Z A=upper ? (v+Q-1)/Q : v/Q;
            return upper ? A*S < Z(p)*U : A*S > Z(p)*U;
        };
        I low=0,high=Q;
        for(int k=0;k<17;k++) {
            I p=(low+high)/2;
            if(positive(p,false)) low=p; else high=p;
        }
        I a=low,b=Q;
        for(int k=0;k<17;k++) {
            I p=(a+b)/2;
            if(positive(p,true)) b=p; else a=p;
        }
        if(!low || b==Q) return false;
        // Check J_t/p > 0 on this root box. Upper-bound U'/p by summation by parts.
        I c=Q,e=Q;
        Z S=0,V=0,W=0,last=0;
        for(int j=1;j<=m;j++) {
            S+=Z(c)*sl[j]/Q;
            Z next=Z(j)*j*e;
            W+=(next-last)*(next>=last?r.b[j]:l.a[j]);
            last=next;
            c=I(Z(c)*low/Q); e=I((Z(e)*b+Q-1)/Q);
            I prob=max(I(0),l.a[j]-r.b[j+1]);
            V+=Z(rate(j))*(j+1)*(Z(c)*prob/Q);
        }
        if(W<0) throw logic_error("W");
        return Z(Q-b)*((l.lo*S)/Q+((l.lo-Q)*V)/Q) > Z(b)*((W+Q-1)/Q);
    }
    State run(const State& s,I x,int d) {
        I y=x+((I(1)<<17)>>d);
        State r=advance(s,d);
        ++trials;
        if(y<=(1<<20) || check(s,r,x,y)) {
            cells++; depth=max(depth,d); return r;
        }
        if(d>=16) throw logic_error("unresolved interval at tick "+to_string(x));
        auto mid=run(s,x,d+1);
        return run(mid,(x+y)/2,d+1);
    }
    void verify() {
        State s; s.a[1]=s.b[1]=Q;
        for(int i=0;i<320;i++) s=run(s,I(i)<<17,0);
    }
};
int main() {
    array<long long,M> cells{},trials{};
    array<int,M> depth{};
    #pragma omp parallel for schedule(dynamic)
    for(int m=32;m<=511;m++){
        try {
            Proof p(m); p.verify();
            cells[m]=p.cells; trials[m]=p.trials; depth[m]=p.depth;
        } catch(const exception& e) {
            #pragma omp critical
            cerr<<"m="<<m<<" "<<e.what()<<"\n";
        }
    }
    long long count=0,tests=0; int d=0;
    for(int m=32;m<=511;m++) {
        if(!cells[m]) return 1;
        count+=cells[m]; tests+=trials[m]; d=max(d,depth[m]);
    }
    cout<<"PASS m=32..511 x=1..40 (8 initial steps per m to x=1)\n"
        <<"accepted cells including initial steps: "<<count<<"\n"
        <<"all attempted cells: "<<tests<<"\nmax bisection depth: "<<d<<"\n";
}
