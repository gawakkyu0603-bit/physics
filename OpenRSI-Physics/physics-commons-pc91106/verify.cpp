// Integer upper bounds for the antipodal-ray integrals.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using namespace std;
using I = int64_t;
using Z = __int128_t;
constexpr I Q=I(1)<<20;
constexpr I Q2=Q*Q;
constexpr I threshold=(2720*Q2)/1000;
long long boxes=0,accepted=0,local=0,cells=0;
int deepest=0,finest=0;

Z value(I x,I b,I d){
  return Z(x)*(Z(x)*(x*x-b*Q)+Z(d)*Q2);
}

I envelope(I l,I r,I b,I B,I d,I D){
  Z e=(Z(12*r*r+2*B*Q)*(r-l)*(r-l)+7)/8;
  Z low=min(value(l,B,d),value(r,B,d))-e;
  Z high=max(value(l,b,D),value(r,b,D))+e;
  Z m=max(Z(0),max(low,-high))/(Z(Q2)*Q);
  return I(1+2*Z(r*r-l*l)*Q2/(4*Z(Q2)+m*m));
}

I upper(I b,I B,I d,I D,int n){
  I step=16*Q/n;
  // Two tails, |polynomial| >= x^4/4 beyond 16.
  I u=1+64*Q2/(3*(1LL<<24));
  for(I l=0;l<16*Q;l+=step){
    u+=envelope(l,l+step,b,B,d,D);
    u+=envelope(l,l+step,b,B,-D,-d);
  }
  cells+=n;
  return u;
}

void prove(I b,I B,I d,I D,int depth=0){
  boxes++; deepest=max(deepest,depth);
  if(b>=2*Q && B<=11*Q/4 && D<=Q/2){local++;return;}
  I prev=1LL<<58;
  for(int n=64;n<=16384;n*=2){
    I u=upper(b,B,d,D,n);
    finest=max(n,finest);
    if(u<threshold){accepted++;return;}
    if(n>=512 && u-threshold>3*(prev-u) && (B-b>Q/128 || D-d>Q/128))break;
    prev=u;
  }
  if(depth>=48 || B-b<=1 || D-d<=1){
    printf("UNRESOLVED %lld %lld %lld %lld / %lld\n",
      (long long)b,(long long)B,(long long)d,(long long)D,(long long)Q);
    exit(1);
  }
  if(Z(B-b)*(B-b)*(B+Q)>Z(3)*(D-d)*(D-d)*Q){
    I mid=(B+b)/2;
    prove(b,mid,d,D,depth+1);prove(mid,B,d,D,depth+1);
  }else{
    I mid=(D+d)/2;
    prove(b,B,d,mid,depth+1);prove(b,B,mid,D,depth+1);
  }
}
int main(){
  prove(0,128*Q,0,1024*Q);
  printf("boxes %lld accepted %lld local %lld radial cells %lld max depth %d finest %d\n",
    boxes,accepted,local,cells,deepest,finest);
  puts("PASS (local rectangle and benchmark require check.py)");
}

