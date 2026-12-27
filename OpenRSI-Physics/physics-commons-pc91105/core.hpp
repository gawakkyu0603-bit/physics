// Outward affine enclosures for four independent variables in [-1,1].
// Use IEEE 754 binary64 round to nearest, no reassociation or fast math.
#pragma once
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
