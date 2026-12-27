// Global swallowtail maximum certificate.  See proof.md for all bounds.
// g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math check.cpp -o check
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <cfenv>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
#ifdef __FAST_MATH__
#error compile without fast math
#endif
#ifdef NDEBUG
#error assertions must be enabled
#endif

// Outward padding after basic binary64 operations, including sqrt.
#ifdef ONE_ULP
inline double up(double x){return nextafter(x,numeric_limits<double>::infinity());}
#else
inline double up(double x){return x+(abs(x)*0x1p-50+0x1p-95);}
#endif
inline double dn(double x){return -up(-x);}
struct I {
    double l,r;
    I(double x=0):l(x),r(x){}
    I(double x,double y):l(x),r(y){}
    double mag()const{return max(abs(l),abs(r));}
};
I pad(double r){return {-r,r};}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.r+b.r)};}
I operator-(I a,I b){return {dn(a.l-b.r),up(a.r-b.l)};}
I operator*(I a,I b){
    double x=a.l*b.l,y=a.l*b.r,z=a.r*b.l,t=a.r*b.r;
    return {dn(min(min(x,y),min(z,t))),up(max(max(x,y),max(z,t)))};
}
I operator*(I a,double b){
    return b>=0 ? I(dn(a.l*b),up(a.r*b)) : I(dn(a.r*b),up(a.l*b));
}
I operator/(I a,double b){assert(b>0);return {dn(a.l/b),up(a.r/b)};}
double norm_up(I x,I y){return up(sqrt(up(up(x.mag()*x.mag())+up(y.mag()*y.mag()))));}
struct Z {I x,y;};
Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
Z operator*(Z a,Z b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
Z operator*(Z a,I b){return {a.x*b,a.y*b};}
Z operator/(Z a,double b){return {a.x/b,a.y/b};}

constexpr int tabsize=320*64;
Z cache[tabsize+1];
void init(){
    for(int i=0;i<=tabsize;i++){
        // exp(i*t) with 0 <= t <= 5/8, followed by nine squarings.
        Z t{0,i/32768.0},v{1,0};
        for(int k=19;k>0;k--)v=Z{1,0}+(v*t)/k;
        v=v+Z{pad(0x1p-60),pad(0x1p-60)};
        for(int k=0;k<9;k++)v=v*v;
        cache[i]=v;
    }
}
Z phase(I x){
    int k=int((x.l+x.r)*32+(x.l+x.r>=0 ? .5 : -.5));
    assert(abs(k)<=tabsize);
    Z a=cache[abs(k)];
    if(k<0)a.y=a.y*(-1.);
    I r=x-I(k/64.),r2=r*r;
    I e=pad((r2*r/6).mag());
    return a*Z{I(1)-r2/2+e,r+e};
}
I realexp(I x){
    I t=x/256;
    assert(t.mag()<=.5);
    I v=1;
    for(int k=13;k>0;k--)v=I(1)+(v*t)/k;
    v=v+pad(0x1p-49);
    for(int k=0;k<8;k++)v=v*v;
    return v;
}

// Negative b curvature everywhere in the stated control box.
struct Box {I a,b,c;};
const Box local{{-3.75,-3.125},{0,.375},{.875,1.5}};
constexpr double target=15995./4096;
array<Z,3> moments(Box p){
    Z m0{},m2{},m4{};
    for(int i=-256;i<=256;i++){
        Z z{i/64.,.25},z2=z*z,z4=z2*z2;
        Z P=(z4*z)/5+((z2*z)*p.a)/3+(z2*p.b)/2+z*p.c;
        Z f=phase(P.x)*realexp(P.y*(-1.));
        m0=m0+f;m2=m2+f*z2;m4=m4+f*z4;
    }
    Z e{pad(0x1p-24),pad(0x1p-24)};
    return {m0/64+e,m2/64+e,m4/64+e};
}
long long local_count[16];
double min_det=1e9;
I half(I x,int bit){double h=(x.l+x.r)*.5;return bit?I(h,x.r):I(x.l,h);}
void curvature(Box p,int d=0){
    auto [m0,m2,m4]=moments(p);
    I det=m0.x*m4.x+m0.y*m4.y-m2.x*m2.x-m2.y*m2.y;
    assert(isfinite(det.l) && d<15);
    if(det.l>0){local_count[d]++;min_det=min(min_det,det.l);return;}
    for(int v=0;v<8;v++)curvature({half(p.a,v&1),half(p.b,v&2),half(p.c,v&4)},d+1);
}

// Envelopes for the five pieces of the real axis.
using G=array<double,3>;
using C=array<I,3>;
struct Qpoly {
    I u,v,w,t;
    I operator()(double x)const{return (((t*x+w)*x+v)*x+u)*x*x;}
};
double upper_exp_neg(double q){
    if(q<=0)return 1;
    double v=up(1/dn(1+dn(q/65536)));
    for(int k=0;k<16;k++)v=up(v*v);
    return v;
}
double tail(double a,double b,double c){
    I A=a,B=A+b,C=B+c;
    Qpoly Q{A*B*C*2/3,(A*B+A*C+B*C)*46/81,(A+B+C)*10/27,I(122)/1215};
    // Pick a dyadic s with Q(s)<=1 and Q(2s)>=1.
    double s=4;
    while(Q(s).r>1)s*=.5;
    assert(Q(2*s).l>=1 && s>=0x1p-20);
    double sum=.5;
    for(int j=1;j<=256;j++)sum=up(sum+upper_exp_neg(Q(s*j/32).l));
    // The extra half endpoint is harmless.
    I result=(I(sum)/32+I(18)/(8*32*32)+I(0x1p-24))*s*up(sqrt(13.0))/3;
    return result.r;
}
C coeff(G g,int i){
    if(i==2)swap(g[0],g[2]);
    I h=g[i==1?1:0],a=g[i==1?0:1],b=g[2],h3=h*h*h;
    I p=i==1?a:a+h,q=i==1?a+h:a,r=i==1?b+h:a+b+h,s=i==1?b:a+b;
    return {h3*p*r/20,h3*(p*s+q*r)/30,h3*q*s/20};
}
C basis(double x){
    I t=x,t2=t*t,t3=t*t2,t4=t*t3;
    return {t2*(10.-t*(20.-t*(15.-t*4))),t3*(10.-t*(15.-t*6)),t4*(5.-t*4)};
}
I area(C c,C f){return c[0]*f[0]+c[1]*f[1]+c[2]*f[2];}
I total(C c){return c[0]+c[1]+c[2];}
double width(C c){
    double l=0,r=1;
    for(int i=0;i<12;i++){
        double t=(l+r)*.5;
        if(area(c,basis(t)).l>=2)r=t;else l=t;
    }
    return r;
}
double simpson(C c){
    // c consists of point coefficients, or narrow enclosures thereof.
    double T=total(c).r;
    int N=T<=4?32:128;
    Z sum{};
    for(int j=0;j<=N;j++){
        I f=area(c,basis(j/double(N)));
        int w=(j==0 || j==N)?1:((j&1)?4:2);
        sum=sum+phase(f)*I(w);
    }
    I u=I(T)*3,v=I(T)*20,w=I(T)*120,z=I(T)*360;
    I err=(u*u*u*u+u*u*v*6+v*v*3+u*w*4+z)/180/N/N/N/N;
    return (I(norm_up(sum.x,sum.y))/(3*N)+err).r;
}
double interior(G g,G h,int i,bool unbounded){
    C lo=coeff(g,i);
    I L=total(lo);
    double bound=g[i]==8 ? numeric_limits<double>::infinity() : h[i];
    if(L.l>=4){
        double a=width(lo);
        C rev={lo[2],lo[1],lo[0]};
        bound=min(bound,up(g[i]*(a+width(rev))));
    }
    if(unbounded)return bound;
    C hi=coeff(h,i);
    I H=total(hi);
    if(H.r<=3){
        bound=min(bound,up(h[i]*simpson(lo)));
    }else if(H.r<=32 && (H-L).r<=4){
        C mid;
        for(int j=0;j<3;j++)mid[j]=(lo[j]+hi[j])/2;
        bound=min(bound,((I(simpson(mid))+(H-L)/4)*h[i]).r);
    }
    return bound;
}
bool inside(G g,G h){
    I p=I(g[0],h[0])/2,q=I(g[2],h[2])/2,t=(p+q+I(g[1],h[1]))/2;
    I a=t*t*(-2.)-p*p-q*q,b=t*(p*p-q*q)*2,c=(t*t-p*p)*(t*t-q*q);
    return a.l>=local.a.l && a.r<=local.a.r && b.mag()<=local.b.r
           && c.l>=local.c.l && c.r<=local.c.r;
}
long long leaves[32][3];
double worst=-1;
void visit(G g,double step,int d){
    assert(d<32);
    if(g[0]<g[2]){leaves[d][0]++;return;}
    // A coordinate at 8 denotes the whole ray [8,infinity).
    int rays=(g[0]==8?1:0)|(g[1]==8?2:0)|(g[2]==8?4:0);
    G h{g[0]+step,g[1]+step,g[2]+step};
    if(!rays && inside(g,h)){leaves[d][1]++;return;}
    I sum=I(tail(g[0],g[1],g[2]))+tail(g[2],g[1],g[0]);
    for(int j=0;j<3;j++)sum=sum+interior(g,h,j,rays!=0);
    assert(isfinite(sum.r));
    if(sum.r<target){leaves[d][2]++;worst=max(worst,sum.r);return;}
    step*=.5;
    for(int i=0;i<8;i++)if(!(i&rays))
        visit({g[0]+(i&1?step:0),g[1]+(i&2?step:0),g[2]+(i&4?step:0)},step,d+1);
}
int main(){
    assert(fegetround()==FE_TONEAREST);
    feclearexcept(FE_ALL_EXCEPT);
    cout<<setprecision(14);
    init();
    auto trial=moments({-3.390625,0,1.22265625});
    cout<<"trial real lower "<<trial[0].x.l<<endl;
    assert(trial[0].x.l>target);
    curvature(local);
    for(int i=0;i<16;i++)if(local_count[i])cout<<"curvature leaves "<<i<<' '<<local_count[i]<<endl;
    cout<<"determinant minimum lower "<<min_det<<endl;
    for(int i=0;i<8;i++)visit({i&1?8.:0.,i&2?8.:0.,i&4?8.:0.},8,0);
    for(int i=0;i<32;i++){
        auto p=leaves[i];
        if(p[0]+p[1]+p[2])cout<<"cover depth "<<i<<" reflection "<<p[0]<<" local "<<p[1]<<" excluded "<<p[2]<<endl;
    }
    cout<<"worst excluded "<<worst<<endl;
    assert(!fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO));
    cout<<"PASS"<<endl;
}
