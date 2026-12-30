# SPDX-License-Identifier: Apache-2.0
# PC-91105. Combined 30 December 2026 from check.py, verify.cpp,
# coarse.hpp and core.hpp at cee013bf3b43bee5100085657d6d6afb50c9c96a.
# Python 3 and g++ (C++17) required. Run with assertions enabled.
# Use IEEE binary64, round to nearest, gradual underflow and no fast math.
if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Part 1. Exact weak-region certificate.
from fractions import Fraction as F
from math import comb


def power_table(lo, hi, degree):
    """Enclose Fourier coefficients of U^j in nonnegative intervals."""
    table = [{0: (F(1), F(1))}]
    terms = {1: (lo, hi), -1: (lo, hi), 2: (1-hi, 1-lo), -2: (1-hi, 1-lo)}
    for _ in range(degree):
        row = {}
        for i, (left, right) in table[-1].items():
            for j, (a, b) in terms.items():
                c, d = row.get(i+j, (0, 0))
                row[i+j] = c + left*a/2, d + right*b/2
        table.append(row)
    return table


def contributions(table, j, k):
    """Lower bounds for the two functionals, omitting z^j s^k."""
    d = 2 + j + 2*k
    # Coefficients of (-1)^(k+1) (U-V)^(2+2k) (U+V)^j.
    coeff = [0]*(d+1)
    for a in range(3+2*k):
        for b in range(j+1):
            coeff[a+b] += (-1)**(a+k+1)*comb(2+2*k, a)*comb(j, b)
    result = [F(0), F(0)]
    for n in range(1, d+1):
        weights = (1 if n == 1 else -3 if n == 3 else 0,
                   1 if n == 3 else 2-n if n >= 4 else 0)
        for i, c in enumerate(coeff):
            for h, weight in enumerate(weights):
                w = c*weight
                if not w:
                    continue
                side = 0 if w > 0 else 1
                x = table[i].get(n, (0, 0))[side]
                y = table[d-i].get(n, (0, 0))[side]
                result[h] += w*x*y
    factor = F(comb(j+k, k), 2**(j+k))
    return tuple(v*factor for v in result)


def certificate(lo, hi):
    z, s, degree = F(1, 8), F(1, 32), 20
    table = power_table(lo, hi, degree)
    g = 2*(lo/2)**2
    delta = (lo*(1-hi)/2)**2 - 2*((1-lo)**2/4)**2
    z2, linear = delta/2, 3*delta
    for d in range(3, degree+1):
        for k in range((d-2)//2+1):
            j = d-2-2*k
            g0, d0 = contributions(table, j, k)
            g += min(g0, 0)*z**j*s**k
            if d <= 4:
                continue
            if k:
                linear += min(d0, 0)*s**(k-1)*z**j
            else:
                z2 += min(d0, 0)*z**(j-2)
    q = z + 2*s
    start = degree//2
    remainder = 8*q**start*((start+1)/(1-q) + q/(1-q)**2)
    return g-remainder, z2-remainder/z**2, linear-remainder/s


def main():
    for i in range(18, 22):
        bounds = certificate(F(i, 32), F(i+1, 32))
        # Display floors, not rounded decimals.
        print(i, "lower bounds x 10^6", *(x*10**6//1 for x in bounds))
        if not all(isinstance(x, F) and x > 0 for x in bounds):
            raise ArithmeticError("weak-region proof failed")
    print("PASS (complement requires verify.cpp)")


if __name__ == "__main__":
    main()


# Part 2. The dyadic subdivision, with both project headers inlined.
CPP = r"""// Verify the nonlinear comparison by exact dyadic subdivision.
// Auxiliary lower bounds at the angular endpoints and near a double root.
// Outward affine enclosures for four independent variables in [-1,1].
// Use IEEE 754 binary64 round to nearest, no reassociation or fast math.
#include <limits>
#include <cmath>
#include <cstdio>
#include <array>
#include <utility>
#include <algorithm>
#include <cstdint>
#include <cassert>
using namespace std;
double sq(double x){return x*x;}
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
constexpr double E=1e-14, tiny=1e-100;
struct A{
 double a,b[4],e;
 A(double c=0):a(c),b{0,0,0,0},e(0){}
 A(double c,double d,int i):A(c){b[i]=d;}
 double w()const{return (e+abs(b[0])+abs(b[1])+abs(b[2])+abs(b[3]))*(1+E)+tiny;}
 bool ok()const{return e>=0. && abs(a)+w()<1e30;}
 static A invalid(){A z;z.e=INFINITY;return z;}
 double lo()const{return ok()?a-w()-abs(a)*E-tiny:-INFINITY;}
 double hi()const{return ok()?a+w()+abs(a)*E+tiny:INFINITY;}
 double mag()const{return ok()?(abs(a)+w())*(1+E)+tiny:INFINITY;}
 friend A operator+(A x,A y){
   if(!x.ok()||!y.ok())return invalid();
   A z(x.a+y.a);
   for(int i=0;i<4;i++)z.b[i]=x.b[i]+y.b[i];
   z.e=(x.e+y.e+E*(abs(z.a)+abs(z.b[0])+abs(z.b[1])+abs(z.b[2])+abs(z.b[3])))*(1+E)+tiny;
   return z;
 }
 friend A operator-(A x){
   x.a=-x.a; for(double& v:x.b)v=-v;return x;
 }
 friend A operator-(A x,A y){return x+(-y);}
 friend A operator*(A x,A y){
   if(!x.ok()||!y.ok())return invalid();
   A z(x.a*y.a);
   for(int i=0;i<4;i++)z.b[i]=x.b[i]*y.a+x.a*y.b[i];
   double u=x.w(),v=y.w();
   z.e=(abs(x.a)*y.e+abs(y.a)*x.e+u*v+E*((abs(x.a)+u)*(abs(y.a)+v)))*(1+E)+tiny;
   return z;
 }
 friend A inv(A x){
   if(!(x.lo()>1e-30))return invalid();
   double u=x.w(),l=x.lo(),d=1/x.a;
   A z(d); for(int i=0;i<4;i++)z.b[i]=-x.b[i]*d*d;
   z.e=l>0 ? (d*d*(x.e+u*u/l)+E*d)*(1+E)+tiny:INFINITY;
   return z;
 }
 friend A operator/(A x,A y){return x*inv(y);}
 friend A sqrt(A x){
   if(!(x.lo()>1e-30))return invalid();
   double u=x.w(),l=x.lo(),d=sqrt(x.a);
   A z(d);for(int i=0;i<4;i++)z.b[i]=x.b[i]/(2*d);
   z.e=l>0 ? ((x.e+u*u/sq(d+sqrt(l)))/(2*d)+E*d)*(1+E)+tiny:INFINITY;
   return z;
 }
};
template<class T>T square(T x){return x*x;}
// Variables defined in proof.md, polynomial and square-root residuals.
template<class T>struct Data{
 T f,j,C,P,Q,L,R;
 Data(T p,T z,T s,T x,bool big){
  T u=p*z,v=(1.-p)*z;
  T f2=((1.-v*x)+sqrt(square(1.-v*x)-u*u*(1.+x)*.5))*.5;
  f=sqrt(f2);
  j=v*(1.+x)/f;
  C=f2+2.*v*x;
  P=p*p*(1.-x); Q=8.*square(1.-p)*(1.-x*x);
  R=2.*v+j*j;
  L=big?1.:s;
 }
 T F(T r){return f+r*j+sqrt(C+r*R);}
 T residual(T t,T s,bool big,bool edge){
   T r=(big?s:1.)*P/t;
   T h=t-(big?s:1.)*Q;
   if(edge)return (1.-r)*sqrt(h)-L*F(r);
   return square(1.-r)*h-square(L*F(r));
 }
 T value(T t,T s,bool big){
   T r=(big?s:1.)*P/t;
   T v=1.-(big?s:1.)*Q/t;
   T W=sqrt(C+r*R), F=f+r*j+W, B=square(f+j+W);
   T a=(1.-r)*W*F+r*v*B;
   if(big) return -(Q/(1.+sqrt(v))+P*v*sqrt(v)*B/a)/t;
   return square(F)*W/(sqrt(t)*a);
 }
};
struct Root{
 A t;
 bool edge;
};
// A numerical root guess supplies an affine predictor. The proof only
// uses the residual bound and the derivative over an enlarged tube.
bool root(Data<A>& d,A s,bool big,Root&out){
 A P=big?s*d.P:d.P,Q=big?s*d.Q:d.Q;
 double lo=max(P.a,Q.a),hi=100;
 auto F=[&](double r){return d.f.a+r*d.j.a+sqrt(d.C.a+r*d.R.a);};
 if((1-P.a/hi)*sqrt(hi-Q.a)<d.L.a*F(P.a/hi))return false;
 for(int i=0;i<52;i++){
   double t=(lo+hi)*.5,r=P.a/t;
   if((1-r)*sqrt(t-Q.a)<d.L.a*F(r))lo=t;else hi=t;
 }
 double t=(lo+hi)*.5,r=P.a/t,h=t-Q.a;
 double W=sqrt(d.C.a+r*d.R.a);
 double u=1-r,F1=d.j.a+d.R.a/(2*W);
 bool edge=u<.35;
 double ct=edge ? u/(2*sqrt(h))+r/t*(sqrt(h)+d.L.a*F1)
         : sq(u)+2*r/t*(u*h+sq(d.L.a)*F(r)*F1);
 if(!(ct>1e-25 && ct<1e25))return false;
 A f=d.residual(A(t),s,big,edge);
 A x(t);for(int i=0;i<4;i++)x.b[i]=-f.b[i]/ct;
 A err=d.residual(x,s,big,edge);
 double diff=err.mag();
 if(!(diff>=0&&diff<=1000))return false;
 for(double scale:{1.5,3.,8.}){
    A test=x;test.e=scale*diff/ct;
    if(test.lo()<=0)continue;
    A rr=P/test, uu=1.-rr, hh=test-Q;
    if(!(uu.lo()>0) && !edge)continue;
    if(edge&&!(hh.lo()>0))continue;
    A w=sqrt(d.C+rr*d.R);
    A Fp=d.j+d.R/(2.*w);
    A der=edge?uu/(2.*sqrt(hh))+rr/test*(sqrt(hh)+d.L*Fp):
        square(uu)+2.*rr/test*(uu*hh+square(d.L)*d.F(rr)*Fp);
    if(!(test.e>0 && der.lo()>0 && (A(test.e)*der-A(diff)).lo()>0))continue;
    out={test,edge};return true;
 }
 return false;
}
// Upper-triangular divided-difference matrices.
template<int n>struct Jet{
 A a[n][n];
 Jet(double x=0):Jet(A(x)){}
 Jet(A x){for(int i=0;i<n;i++)a[i][i]=x;}
 A* operator[](int i){return a[i];}
 friend Jet operator+(Jet x,Jet y){
   for(int i=0;i<n;i++)for(int j=i;j<n;j++)x[i][j]=x[i][j]+y[i][j];
   return x;
 }
 friend Jet operator-(Jet x){
   for(int i=0;i<n;i++)for(int j=i;j<n;j++)x[i][j]=-x[i][j];
   return x;
 }
 friend Jet operator-(Jet x,Jet y){return x+(-y);}
 friend Jet operator*(Jet x,Jet y){
   Jet z;
   for(int i=0;i<n;i++)for(int j=i;j<n;j++){
      z[i][j]=x[i][i]*y[i][j];
      for(int k=i+1;k<=j;k++)z[i][j]=z[i][j]+x[i][k]*y[k][j];
   }
   return z;
 }
 friend Jet operator/(Jet x,Jet y){
   Jet z;
   for(int j=0;j<n;j++){
     A w=inv(y[j][j]);
     for(int i=0;i<=j;i++){
       A a=x[i][j];
       for(int k=i;k<j;k++)a=a-z[i][k]*y[k][j];
       z[i][j]=a*w;
     }
   }
   return z;
 }
 friend Jet sqrt(Jet x){
   Jet z;
   for(int j=0;j<n;j++){
     z[j][j]=sqrt(x[j][j]);
     for(int i=j-1;i>=0;i--){
       A a=x[i][j];
       for(int k=i+1;k<j;k++)a=a-z[i][k]*z[k][j];
       z[i][j]=a/(z[i][i]+z[j][j]);
     }
   }
   return z;
 }
};
template<int n> Jet<n> jet(A p,A z,A s,array<A,n> args,array<Root,n> roots,bool big){
 using J=Jet<n>;
 J x,t;
 for(int i=0;i<n;i++){
  x[i][i]=args[i];t[i][i]=roots[i].t;
  if(i)x[i-1][i]=1.;
 }
 Data<J>d(p,z,s,x,big);
 bool edge=true;
 for(auto a:roots)edge&=a.edge;
 J P0=(big?J(s):1.)*d.P, Q0=(big?J(s):1.)*d.Q;
 J r=P0/t, h=t-Q0, w=sqrt(d.C+r*d.R), F=d.F(r);
 // The coefficient of t[i][j] is computed by differentiating the
 // matrix operations with respect to this one entry.
 for(int k=1;k<n;k++){
   J res=d.residual(t,s,big,edge);
   for(int i=0;i+k<n;i++){
      int j=i+k;
      A ri=r[i][i],rj=r[j][j],ui=1.-ri,uj=1.-rj;
      A rt=ri/t[j][j];
      A ft=d.j[j][j]+d.R[j][j]/(w[i][i]+w[j][j]);
      A L=d.L[i][i];
      A der=edge ? ui/(sqrt(h[i][i])+sqrt(h[j][j]))+rt*(sqrt(h[j][j])+L*ft):
         square(ui)+rt*((ui+uj)*h[j][j]+square(L)*(F[i][i]+F[j][j])*ft);
      t[i][j]=-res[i][j]/der;
   }
 }
 return d.value(t,s,big);
}

double coarse(A p,A s,A x,bool big,Data<A>& d){
 double bound=-INFINITY;
 auto keep=[&](A y){bound=max(bound,y.lo());};
 A dx=A(1.)-x.lo(),ex=A(1.)+x.hi(), l=s.lo(),L=s.hi(),P=p.hi(),m=p.lo();
 if(x.hi()<=-.875 && P.a<.125){
    A K=2.*max((4.*P).hi(),(20.*ex).hi());
    keep(big?-.5*K:1./sqrt(L*L+K));
 }
 if(x.lo()>=.5){
   A K=2.*dx*(P*P+8.*square(1.-m));
   keep(big?-K:l/(L*L+K));
   if(!big&&P.a<.25)keep(.31/sqrt(square(L)+8.*dx));
   if(!big&&m.a>0)keep(.5/sqrt(square(L)+dx*square(P+4.*(1.-m))/m));
 }
 if(!big&&d.f.lo()>0&&d.C.lo()>0&&d.j.hi()<1.e4){
   double plo=max(0.,d.P.lo()),phi=d.P.hi(),qlo=max(0.,d.Q.lo()),qhi=d.Q.hi();
   auto t=[&](bool high){
     double a=high?phi:plo,b=high?qhi:qlo,
      f=high?d.f.hi():d.f.lo(),j=high?d.j.hi():max(0.,d.j.lo()),
      c=high?d.C.hi():d.C.lo(),R=high?d.R.hi():max(0.,d.R.lo()),k=high?L.a:max(0.,l.a);
     double u=max(a,b),v=1.e12;
     for(int i=0;i<85;i++){
       double y=.5*(u+v),r=a/y;
       if((1.-r)*sqrt(y-b)>k*(f+r*j+sqrt(c+r*R)))v=y;else u=y;
     }
     // Validate the proposed bracket by enclosing the endpoint residual.
     double y=high?v*(1+1.e-8):u*(1-1.e-8);
     if(!(y>max(a,b)))return high?1.e12:max(a,b);
     A r=A(a)/A(y);
     A residual=(1.-r)*sqrt(A(y)-b)-k*(A(f)+r*j+sqrt(A(c)+r*R));
     if(high)return residual.lo()>0.?y:1.e12;
     return residual.hi()<0.?y:max(a,b);
   };
   double tl=t(false),th=t(true);
   if(tl>1.e-7&&th<1.e6){
     A rlo=A(plo)/th,rhi=min(1.,(A(phi)/tl).hi()),vhi=1.-A(qlo)/th;
     A W=sqrt(d.C.lo()+rlo*max(0.,d.R.lo()));
     A F=d.f.lo()+rlo*max(0.,d.j.lo())+W;
     A M=1.-rlo;
     A D=M/F+rhi*vhi*square(1.+M*d.j.hi()/F)/W;
     keep(1./(sqrt(A(th))*D));
   }
 }
 return bound;
}

#include <cfenv>
#if defined(__FAST_MATH__)
#error fast math is incompatible with the error bounds
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
constexpr double bad=-1.e6;
struct Job{
 A p,z,s,U,B,C;
 bool big,raw,va,vb;
 Root ra,rb;
 bool setup(){
   Data<A>da(p,z,s,-1.,big),db(p,z,s,0.,big);
   va=root(da,s,big,ra);
   U=va?da.value(ra.t,s,big):A(bad);
   vb=!raw&&root(db,s,big,rb);
   if(raw&&!va)return false;
   if(!raw&&!vb)return false;
   B=vb?db.value(rb.t,s,big):A(bad);
   C=raw?A(0.):jet<2>(p,z,s,{0.,0.},{rb,rb},big)[0][1];
   return C.ok() && C.e<1.;
 }
 int pass(A x){
   Data<A> dx(p,z,s,x,big);
   Root rx;
   bool vx=root(dx,s,big,rx);
   A X=vx?dx.value(rx.t,s,big):A(bad);
   auto diff=[&](A f){
     A g=C*x*(1.+x);
     return (C.hi()<0||(X-f-g).lo()>0)&&(C.lo()>0||(X-f-g*(1.-2.*x)).lo()>0);
   };
   if(vx&&((va&&diff(U))||(vb&&diff(B))||(va&&vb&&diff(B+x*x*(U-B)))))return 1;
   if((!big&&(!vx||s.a<.25))||abs(x.a)>.8){
      A save=X;X=coarse(p,s,x,big,dx);
      if((va&&diff(U))||(vb&&diff(B)))return 2;
      X=save;
   }
   if(!vx)return -1;
   if(va&&x.a<-.25){
    A D=jet<2>(p,z,s,{-1.,x},{ra,rx},big)[0][1];
    if(vb&&C.lo()>0&&(D-(1.-x)*(B-U)-C*x).lo()>0)return 5;
    if((C.hi()<0||(D-C*x).lo()>0)&&(C.lo()>0||(D-C*x*(1.-2.*x)).lo()>0))return 3;
   }
   if(vb&&abs(x.a)<.6){
    A D=jet<3>(p,z,s,{0.,0.,x},{rb,rb,rx},big)[0][2];
    if(va&&C.lo()>0&&(D-(U-B)-C).lo()>0)return 6;
    if((C.hi()<0||(D-C).lo()>0)&&(C.lo()>0||(D+C*(1.+2.*x)).lo()>0))return 4;
   }
   return -2;
 }
};
using Box=array<double,8>;
struct Audit{
 unsigned long long n=0,counts[7]={};
 int depth=0;
 bool ok=true;
 bool big;
 void run(Box b,int d=0){
   if(!ok)return;
   depth=max(depth,d);
   if(d>45||n>=5000000){ok=false;return;}
   double p=b[0],z=b[1],s=b[2],x=b[3],ep=b[4],ez=b[5],es=b[6],ex=b[7];
   if(big&&p-ep>=.5625&&p+ep<=.6875&&z+ez<=.125&&s+es<=.03125){counts[0]++;return;}
   const double threshold=big?.6875:.5625;
   if(p-ep<threshold && p+ep>threshold){ok=false;return;}
   bool raw=p-ep>=threshold;
   int j=0; double scale=ep;
   auto choose=[&](int k,double w){if(w>scale){scale=w;j=k;}};
   choose(1,ez*(big?.32:.23));
   choose(2,es*(big?.6:.8));
   choose(3,ex*(.34+(.32*abs(x)+.1)/(1.15-abs(x))));
   if(scale<.09){
    n++;
    Job job;job.p=A(p,ep,0);job.z=A(z,ez,1);job.s=A(s,es,2);job.big=big;job.raw=raw;
    bool ok=job.setup();
    int r=ok?job.pass(A(x,ex,3)):-3;
    if(r>0){counts[r]++;return;}
    if(!ok&&j==3)j=ep>=es*.8?0:2;
   }
   b[j+4]*=.5;b[j]-=b[j+4];run(b,d+1);b[j]+=2*b[j+4];run(b,d+1);
 }
};
int main(){
 constexpr int M=16;
 Audit jobs[2*M];
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<2*M;i++){
   Audit& a=jobs[i];a.big=i/M;
   if(fegetround()!=FE_TONEAREST){a.ok=false;continue;}
   a.run({((i%M)+.5)/M,.5,.5,0.,.5/M,.5,.5,1.});
 }
 bool ok=true;
 unsigned long long counts[7]={},tests=0;
 for(int i=0;i<2*M;i++){
   Audit& a=jobs[i];
   ok &= a.ok;tests+=a.n;
   printf("region %2d  tests %7llu  max depth %2d  %s\n",i,a.n,a.depth,a.ok?"closed":"UNRESOLVED");
   for(int j=0;j<7;j++)counts[j]+=a.counts[j];
 }
 printf("tests %llu\nleaves by rule",tests);
 for(auto c:counts)printf(" %llu",c);
 puts(ok?"\nPASS (weak cylinder requires check.py)":"\nFAILED");
 return ok?0:1;
}
"""


def verify_complement():
    from pathlib import Path
    from subprocess import run
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as temp:
        path = Path(temp)
        source = path / "verify.cpp"
        binary = path / "verify"
        source.write_text(CPP, encoding="utf-8")
        run(["g++", "-std=c++17", "-O3", "-fno-fast-math",
             "-ffp-contract=off", "-fno-math-errno", str(source),
             "-o", str(binary)], check=True)
        print("\nC++ output", flush=True)
        run([str(binary)], check=True)


if __name__ == "__main__":
    verify_complement()
