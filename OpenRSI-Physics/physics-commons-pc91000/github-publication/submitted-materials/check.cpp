// PC-91000. Build with GCC, -O3 -ffp-contract=off -fno-fast-math.
// Keep assertions enabled. See solution.md for the mathematical error bounds.
#ifdef NDEBUG
#error Assertions required
#endif
#ifdef __FAST_MATH__
#error Fast math is not supported
#endif
#include <flint/arb_hypgeom.h>
#include <mpfr.h>
#include <cassert>
#include <cmath>
#include <cfenv>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <array>

using std::min, std::max, std::vector, std::array;
constexpr double inf=std::numeric_limits<double>::infinity();
double down(double a){return std::nextafter(a,-inf);}
double up(double a){return std::nextafter(a,inf);}
struct I{
    double l,u;
    I(double x=0):l(x),u(x){}
    I(double a,double b):l(a),u(b){assert(a<=b && std::isfinite(a) && std::isfinite(b));}
    double mid()const{return (l+u)*.5;}
};
I operator+(I a,I b){return {down(a.l+b.l),up(a.u+b.u)};}
I operator-(I a,I b){return {down(a.l-b.u),up(a.u-b.l)};}
I operator*(I a,I b){
    double p=a.l*b.l,q=a.u*b.l,r=a.l*b.u,s=a.u*b.u;
    return {down(min(min(p,q),min(r,s))),up(max(max(p,q),max(r,s)))};
}
I operator/(I a,I b){assert(b.l>0);return a*I(down(1./b.u),up(1./b.l));}
double mag(I x){return max(-x.l,x.u);}
I unary(I a,int (*f)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t)){
    mpfr_t x; mpfr_init2(x,64);
    mpfr_set_d(x,a.l,MPFR_RNDN);f(x,x,MPFR_RNDD);double l=mpfr_get_d(x,MPFR_RNDD);
    mpfr_set_d(x,a.u,MPFR_RNDN);f(x,x,MPFR_RNDU);double u=mpfr_get_d(x,MPFR_RNDU);
    mpfr_clear(x);return {l,u};
}
I iexp(I a){return unary(a,mpfr_exp);}
I ilog(I a){assert(a.l>0);return unary(a,mpfr_log);}
I pm(double t){return {-t,t};}
I ball(arb_t x){
    arf_t lo,hi;arf_init(lo);arf_init(hi);
    arb_get_interval_arf(lo,hi,x,100);
    I y(arf_get_d(lo,ARF_RND_FLOOR),arf_get_d(hi,ARF_RND_CEIL));
    arf_clear(lo);arf_clear(hi);return y;
}
const I pi(3.141592653589792,3.141592653589795);
const I ratio(2.0942137164,2.0942137165);
// Use a table of directed MPFR values and Taylor bounds between nodes.
constexpr int D=128, M=701*D;
vector<I> table;
void prep(){
    table.reserve(2*M+1);
    for(int j=-M;j<=M;j++)table.push_back(iexp(double(j)/D));
}
I exponential(I x){
    if(x.u<-700)return {0,1e-304};
    int j=int(std::floor(x.l*D));
    assert(-M<=j && j<=M);
    I y=x-double(j)/D;
    assert(mag(y)<.01);
    // Horner form of degree five, |remainder| < 2e-15.
    I p=1+y*(1+y*(1+y*(1+y*(1+y/5)/4)/3)/2);
    return table[j+M]*(p+pm(2e-15));
}
struct Node{I z,w,X,Y;};
struct Angle{I c,d;};
struct Rule{
    double upper,Q;
    int N,P;
    vector<Node> nodes;
    vector<Angle> angles;
    Rule(double r):upper(r),Q(4*r+16),N(72+int(4*r)),P(128+2*int(std::ceil(2.3*r))){
        assert(r>=1 && r<=256 && N<=1096 && P<=1306);
        arb_t t,w,h,u,v;
        arb_init(t);arb_init(w);arb_init(h);arb_init(u);arb_init(v);
        arb_const_pi(h,120);arb_mul_2exp_si(h,h,-1);
        for(int k=0;k<N;++k){
            arb_hypgeom_legendre_p_ui_root(t,w,N,k,110);
            arb_add_ui(t,t,1,110);arb_mul(t,t,h,110);arb_mul(w,w,h,110);
            arb_sin(v,t,110);arb_mul_2exp_si(u,t,-1);
            arb_sin(u,u,110);arb_mul_2exp_si(u,u,1);
            nodes.push_back({ball(t),ball(w),ball(u),ball(v)});
        }
        for(int k=0;k<=P/2;++k){
            arb_set_ui(t,2*k);arb_div_ui(t,t,P,110);
            arb_cos_pi(u,t,110);arb_mul_2exp_si(t,t,1);arb_cos_pi(v,t,110);
            angles.push_back({ball(u),ball(v)});
        }
        arb_clear(t);arb_clear(w);arb_clear(h);arb_clear(u);arb_clear(v);
    }
};

struct Point{double a,b;};
struct Cell{
    double lo,hi,left,right;
    // All finite-cell vertices and midpoints are exact dyadics.
    // At depth d the product has at most d+4 significant bits.
    Point at(double r,double w)const{return {r*(1-w),r*w};}
    Point middle()const{return at((lo+hi)/2,(left+right)/2);}
    array<Point,4> ends()const{return {at(lo,left),at(lo,right),at(hi,left),at(hi,right)};}
};
struct Values{I h,x,y,z;};
struct Term{I z,h,x,y;};
struct Kernel{
    const Rule &g;
    vector<Term> list;
    Kernel(const Rule &g,Point v,int d):g(g){
        assert(v.a>=0 && v.b>=0 && v.a+v.b<=g.upper);
        list.reserve(2*g.N);
        for(int side=0;side<2;++side)for(auto &p:g.nodes){
            I X=p.X,Y=(side ? -d:d)*p.Y,z=side ? 2*pi-p.z:p.z;
            I h,x,y;
            for(int k=0;k<=g.P/2;++k){
                I s=X*g.angles[k].c,t=Y*g.angles[k].d;
                I f=exponential(v.a*s+v.b*t);
                if(k && k!=g.P/2) f=f*2;
                h=h+f;x=x+f*s;y=y+f*t;
            }
            I m=p.w/g.P;
            list.push_back({z,h*m,x*m,y*m});
        }
    }
    Values calc(double q,bool all)const{
        assert(q>=0 && q<=g.Q);
        I h,x,y,z;
        for(int j=0;j<(all ? 2 : 1)*g.N;++j){
            auto &p=list[j];
            I f=exponential((-q)*p.z);
            h=h+p.h*f;x=x+p.x*f;y=y+p.y*f;z=z+p.h*f*p.z;
        }
        I err=pm(1e-18);
        return {h+err,x+err,y+err,z+err};
    }
    // Nonrigorous proposal only. The proof rechecks the proposed q.
    double trial(double q,bool all)const{
        double h=0;
        for(int j=0;j<(all ? 2 : 1)*g.N;++j){
            auto &p=list[j];
            h+=p.h.mid()*std::exp(-q*p.z.mid());
        }
        return q-1/h;
    }
    double guess(bool all)const{
        double l=.01,r=g.upper+5;
        for(int i=0;i<42;++i){
            double a=l+(r-l)*.37,b=r-(r-l)*.37;
            if(trial(a,all)<trial(b,all)) l=a;
            else r=b;
        }
        return (l+r)/2;
    }
};
struct Plane{
    Point v;
    I a,b,n,loss;
    I bias(Point p)const{return n+a*(I(p.a)-v.a)+b*(I(p.b)-v.b);}
    I target(Point p)const{return ratio*(bias(p)-loss);}
};
Plane support(const Kernel &k,Point v,bool all){
    double q=k.guess(all);
    auto [h,x,y,z]=k.calc(q,all);
    return {v,x/z,y/z,q,1/h};
}
long long evals,leaves,splits,local_count;
int max_depth;
struct Forward{
    const Kernel &k;
    double T;
    double log_bound(double s)const{
        ++evals;
        I q=I(T)+s;
        assert(q.l>0);
        I H=k.calc(q.l,true).h;
        return ilog(H/(1-iexp((0-2*pi)*q.l))).u;
    }
    bool interval(double l,double u,double L,double U,int d)const{
        if((ilog(u)+L).u<0)return true;
        if((ilog(u)+U).u>=0 || d>58)return false;
        double t=L>U ? std::clamp((u-l)/(L-U),l,u) : u;
        assert(t>0);
        I c=ilog(t)-1;
        if((c+I(l)/t+L).u<0 && (c+I(u)/t+U).u<0)return true;
        double m=(u+l)*.5;
        if(!(l<m && m<u))return false;
        double M=log_bound(m);
        return interval(l,m,L,M,d+1) && interval(m,u,M,U,d+1);
    }
    bool piece(double l,double u)const{
        if(l>=u)return true;
        return interval(l,u,log_bound(l),log_bound(u),0);
    }
    bool prove(double R,bool local)const{
        if(T>=R)return true;
        if(T<=0 || (I(R)*R/(2*(I(k.g.Q)-R))).u>=T)return false;
        double tail=down(k.g.Q-T);
        // Cover q below Q including roundoff at the endpoint.
        tail=down(tail);
        if((I(R)*R/(2*(I(T)+tail-R))).u>=T)return false;
        return local ? piece(0,1.448) && piece(1.466,tail):piece(0,tail);
    }
};

const I a0=I(14.753457079016234)+pm(1e-13);
const I b0=I(9.634253885406523)+pm(1e-13);
const I p0=I(19.95029693244396)+pm(1e-13);
const I n0=I(10.46378250988501)+pm(1e-13);
const double kappa=.53,pa=1.3972,pb=.83934,na=.6796,nb=.57565;
bool inside(const Plane &p,const Cell &c){
    for(auto v:c.ends()){
        I x=v.a-a0,y=v.b-b0-kappa*x;
        I u=p.target(v)+I(1.448,1.466)-p0-pa*x-pb*y;
        if(mag(x)>.01 || mag(y)>.02 || mag(u)>.02)return false;
    }
    return true;
}
bool valid(const Plane &p,const Cell &c,bool all){
    for(auto v:c.ends())if(p.bias(v).l<=(all ? v.b:0.))return false;
    return true;
}
void solve(const Rule &g,Cell c,int depth=0){
    max_depth=max(max_depth,depth);
    Point v=c.middle();
    Kernel reverse(g,v,-1);
    Plane p=support(reverse,v,true);
    bool all=valid(p,c,true);
    if(!all)p=support(reverse,v,false);
    bool local=inside(p,c);
    bool ok=valid(p,c,all);
    for(auto vtx:c.ends()){
        if(!ok)break;
        double T=p.target(vtx).l;
        if(T>=vtx.a+vtx.b)continue;
        Kernel forward(g,vtx,1);
        ok=Forward{forward,T}.prove(vtx.a+vtx.b,local);
    }
    if(ok){++leaves;if(local)++local_count;return;}
    if(depth>=38){
        std::fprintf(stderr,"Unresolved %.17g %.17g %.17g %.17g (local=%d)\n",
            c.lo,c.hi,c.left,c.right,int(local));
        std::abort();
    }
    ++splits;
    Cell a=c,b=c;
    if((c.hi-c.lo)>6*(c.right-c.left)*(c.hi+c.lo)/2){
        a.hi=b.lo=(c.lo+c.hi)/2;
    }else a.right=b.left=(c.left+c.right)/2;
    solve(g,a,depth+1); solve(g,b,depth+1);
}
void infinite(const Rule &g){
    Cell c{256,256,0,1};
    Point v=c.at(256,22818./65536);
    Kernel k(g,v,-1);
    Plane p=support(k,v,false);
    assert(valid(p,c,false));
    assert((ratio*p.a).l>1 && (ratio*p.b).l>1);
    for(auto x:{c.at(256,0),c.at(256,1)}){
        Kernel forward(g,x,1);
        double T=p.target(x).l;
        assert((Forward{forward,T}.prove(256,false)));
        std::printf("infinite %.8f %.8f slopes %.9f %.9f\n",x.a,T,(ratio*p.a).l,(ratio*p.b).l);
    }
}

void local_check(const Rule &g);
int main(){
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
    assert(std::fegetround()==FE_TONEAREST);
    std::setbuf(stdout,nullptr);
    prep();
    for(int r=1;r<=256;r*=2){
        Rule g(r);
        if(r==32)local_check(g);
        if(r==256)infinite(g);
        leaves=splits=evals=local_count=max_depth=0;
        solve(g,{r*.5,double(r),0,1});
        assert(leaves==splits+1);
        std::printf("R <= %3d   cells %lld  depth %d  local %lld  endpoints %lld\n",
            r,leaves,max_depth,local_count,evals);
    }
    std::puts("PASS all amplitude ranges and local comparison");
    flint_cleanup();
    return 0;
}
using Matrix=array<array<I,3>,3>;
void local_check(const Rule &g){
    // In the coordinates (x,y,u), q is affine and w=1-exp(-2*pi*q).
    Matrix H{};
    I candidate=1;
    for(int d:{1,-1}){
        const bool forward=(d==1);
        const I q0=forward ? p0:n0;
        const array<I,3> slope{forward ? pa:na,forward ? pb:nb,forward ? 1.:0.};
        const array<I,3> box{pm(.01),pm(.02),pm(.02)};
        I q=q0;
        for(int i=0;i<3;i++)q=q+slope[i]*box[i];
        assert(q.l>0 && (forward || q.l>(b0+kappa*box[0]+box[1]).u));
        I h,h0;
        array<I,3> dh{};
        Matrix ddh{};
        for(int side=0;side<2;side++)for(auto &p:g.nodes){
            I z=side ? 2*pi-p.z:p.z;
            for(int k=0;k<=g.P/2;k++){
                I X=p.X*g.angles[k].c;
                I Y=(side ? -d:d)*p.Y*g.angles[k].d;
                const array<I,3> f{X+kappa*Y-slope[0]*z,Y-slope[1]*z,0-slope[2]*z};
                I e=a0*X+b0*Y-q0*z;
                h0=h0+p.w*exponential(e)*(k && k!=g.P/2 ? 2:1)/g.P;
                for(int i=0;i<3;i++)e=e+f[i]*box[i];
                I w=p.w*iexp(e)*(k && k!=g.P/2 ? 2:1)/g.P;
                h=h+w;
                for(int i=0;i<3;i++){
                    dh[i]=dh[i]+w*f[i];
                    for(int j=0;j<3;j++)ddh[i][j]=ddh[i][j]+w*f[i]*f[j];
                }
            }
        }
        I err=pm(1e-18);
        h=h+err;
        I height=q0-(1-iexp((0-2*pi)*q0))/(h0+err);
        candidate=forward ? height : candidate/height;
        for(int i=0;i<3;i++){
            dh[i]=dh[i]+err;
            for(int j=0;j<3;j++)ddh[i][j]=ddh[i][j]+err;
        }
        I ex=iexp((0-2*pi)*q),w=1-ex,wp=2*pi*ex,wpp=(0-2*pi)*wp;
        for(int i=0;i<3;i++)for(int j=0;j<3;j++){
            I val=(0-wpp)*slope[i]*slope[j]/h
                +(wp*(slope[i]*dh[j]+slope[j]*dh[i])+w*ddh[i][j])/(h*h)
                -2*w*dh[i]*dh[j]/(h*h*h);
            H[i][j]=H[i][j]+(forward ? I(1):0-ratio)*val;
        }
    }
    assert(candidate.l>ratio.l && candidate.u<ratio.u);
    std::printf("candidate ratio endpoints (rounded) %.17g %.17g\n",candidate.l,candidate.u);
    // Strict row diagonal dominance after positive diagonal scaling.
    const array<double,3> scale{1,.1,.1};
    for(int i=0;i<3;i++){
        I bound=H[i][i]*scale[i];
        for(int j=0;j<3;j++)if(i!=j)bound=bound+mag(H[i][j])*I(scale[j]);
        std::printf("local Hessian row %d  upper %.10g\n",i,bound.u);
        assert(bound.u<0);
    }
}
