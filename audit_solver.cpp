#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
struct Q { int p=0,q=0; Q operator+(Q b) const {return {p+b.p,q+b.q};} Q operator-(Q b) const {return {p-b.p,q-b.q};} Q operator-() const {return {-p,-q};} };
bool neg(Q a){if(!a.p) return a.q<0; if(!a.q) return a.p<0; if(a.p<0&&a.q<0)return true; if(a.p>0&&a.q<0)return false; long long pp=1LL*a.p*a.p,qq=5LL*a.q*a.q;return a.p>0?pp<qq:pp>qq;}
bool operator<(Q a,Q b){return neg(a-b);}
bool operator==(Q a,Q b){return a.p==b.p&&a.q==b.q;}
Q twice(Q a){return {2*a.p,2*a.q};}
Q twophi(Q a){return {a.p+5*a.q,a.p+a.q};}
using V=array<int,5>; using Bounds=array<Q,5>; using Pattern=vector<int>;
const array<Q,5> dot={Q{4,0},{-1,-1},{-1,1},{-1,1},{-1,-1}};
const array<Q,4> B={Q{1,1},{3,1},{3,1},{1,1}};
struct State {int s0,s;V n;Bounds lo,hi; string path;};
bool valid(const Bounds& L,const Bounds& U){
 for(int k=0;k<5;k++)if(!(L[k]<U[k]))return false;
 for(int k=0;k<5;k++){int a=(k+4)%5,b=(k+1)%5,c=(k+2)%5,d=(k+3)%5;
 if(!neg(twice(L[a])+twophi(L[k])+twice(L[b])))return false;
 if(!neg(-(twice(U[a])+twophi(U[k])+twice(U[b]))))return false;
 if(!neg(twophi(L[c])+twophi(L[d])-twice(U[k])))return false;
 if(!neg(-(twophi(U[c])+twophi(U[d])-twice(L[k]))))return false;
 }return true;
}
bool contains(const State&a,const State&b){for(int k=0;k<5;k++)if(b.lo[k]<a.lo[k]||a.hi[k]<b.hi[k])return false;return true;}
int solve(const V&a,const Pattern&p,int cap,bool witness=false){
 array<vector<pair<int,int>>,12> moves;
 for(int d=0;d<5;d++)if(a[d]){moves[a[d]].push_back({d,1});moves[12-a[d]].push_back({d,-1});}
 vector<State> cur;
 for(int s=0;s<4;s++){State c{};c.s0=c.s=s;for(int k=0;k<5;k++){c.lo[k]=s%2?Q{-8,0}:-B[s];c.hi[k]=s%2?B[s]:Q{8,0};}cur.push_back(c);}
 for(int t=0;t<cap;t++){
  map<pair<int,V>,vector<State>> next;
  for(const auto&c:cur)for(auto [d,sign]:moves[p[t%p.size()]]){
   int s=c.s+sign;if(s<0||s>3)continue;
   State n=c;n.s=s;n.n[d]+=sign; if(witness)n.path+=char('0'+2*d+(sign<0));
   for(int k=0;k<5;k++){
    Q proj{};for(int j=0;j<5;j++){Q f=dot[(j-k+5)%5];proj.p+=n.n[j]*f.p;proj.q+=n.n[j]*f.q;}
    if(s%2){Q v=B[s]-proj;if(v<n.hi[k])n.hi[k]=v;}
    else{Q v=-B[s]-proj;if(n.lo[k]<v)n.lo[k]=v;}
   }
   if(!valid(n.lo,n.hi))continue;
   auto& bucket=next[{n.s0,n.n}];
   bool dominated=false;
   for(const auto&o:bucket)if(contains(o,n)){dominated=true;break;}
   if(dominated)continue;
   bucket.erase(remove_if(bucket.begin(),bucket.end(),[&](const State&o){return contains(n,o);}),bucket.end());
   bucket.push_back(n);
  }
  if(next.empty()){
   if(witness){const auto& w=cur.front();cout<<"layer,"<<w.s0<<"\npath,"<<w.path<<"\n";for(int k=0;k<5;k++)cout<<"bound,"<<k<<","<<w.lo[k].p<<","<<w.lo[k].q<<","<<w.hi[k].p<<","<<w.hi[k].q<<"\n";}
   return t;
  }
  cur.clear();for(auto &[key,bucket]:next)cur.insert(cur.end(),bucket.begin(),bucket.end());
 }
 return cap; // right-censored: at least cap, not an exact maximum
}
bool reaches(const V&a,const Pattern&p,int cap){
 array<vector<pair<int,int>>,12> moves;
 for(int d=0;d<5;d++)if(a[d]){moves[a[d]].push_back({d,1});moves[12-a[d]].push_back({d,-1});}
 vector<map<pair<int,V>,vector<State>>> failed(cap);
 auto dfs=[&](auto&&self,State c,int t)->bool{
  if(t==cap)return true;
  auto& cache=failed[t][{c.s0,c.n}];for(auto &o:cache)if(contains(o,c))return false;
  for(auto [d,sign]:moves[p[t%p.size()]]){
   int s=c.s+sign;if(s<0||s>3)continue;
   State n=c;n.s=s;n.n[d]+=sign;
   for(int k=0;k<5;k++){
    Q proj{};for(int j=0;j<5;j++){Q f=dot[(j-k+5)%5];proj.p+=n.n[j]*f.p;proj.q+=n.n[j]*f.q;}
    if(s%2){Q v=B[s]-proj;if(v<n.hi[k])n.hi[k]=v;}
    else{Q v=-B[s]-proj;if(n.lo[k]<v)n.lo[k]=v;}
   }
   if(valid(n.lo,n.hi)&&self(self,n,t+1))return true;
  }
  cache.erase(remove_if(cache.begin(),cache.end(),[&](const State&o){return contains(c,o);}),cache.end());cache.push_back(c);return false;
 };
 for(int s=0;s<4;s++){State c{};c.s0=c.s=s;for(int k=0;k<5;k++){c.lo[k]=s%2?Q{-8,0}:-B[s];c.hi[k]=s%2?B[s]:Q{8,0};}if(dfs(dfs,c,0))return true;}
 return false;
}
pair<long long,int> grid_mean(const V&a,const Pattern&p,double h=0.08,int cap=1000){
 const double pi=acos(-1.0),phi=(1.0+sqrt(5.0))/2.0;
 array<pair<double,double>,5> ep;
 for(int k=0;k<5;k++)ep[k]={cos(4.0*pi*k/5.0),sin(4.0*pi*k/5.0)};
 array<double,4> bf={phi/2.0,phi*phi/2.0,phi*phi/2.0,phi/2.0};
 array<double,4> sf={-1.0,1.0,-1.0,1.0};
 auto inside=[&](double x,double y,int s){
  for(int k=0;k<5;k++)if(bf[s]-sf[s]*(x*ep[k].first+y*ep[k].second)<=0.0)return false;
  return true;
 };
 array<vector<pair<int,int>>,12> moves;
 for(int d=0;d<5;d++)if(a[d]){moves[a[d]].push_back({d,1});moves[12-a[d]].push_back({d,-1});}
 long long total=0; int cnt=0;
 for(int s0=0;s0<4;s0++)for(int ix=-27;ix<=27;ix++)for(int iy=-27;iy<=27;iy++){
  double x0=h*ix,y0=h*iy;
  if(!inside(x0,y0,s0))continue;
  cnt++;
  set<pair<V,int>> cur={{{0,0,0,0,0},s0}};
  int step=0;
  while(!cur.empty()&&step<cap){
   set<pair<V,int>> nxt;
   for(const auto&[n,s]:cur)for(auto[d,sgn]:moves[p[step%p.size()]]){
    int ns=s+sgn;if(ns<0||ns>3)continue;
    V nn=n;nn[d]+=sgn;
    double xx=x0,yy=y0;
    for(int j=0;j<5;j++){xx+=nn[j]*ep[j].first;yy+=nn[j]*ep[j].second;}
    if(inside(xx,yy,ns))nxt.insert({nn,ns});
   }
   if(nxt.empty())break;
   cur.swap(nxt);step++;
  }
  assert(step<cap);
  total+=step;
 }
 return {total,cnt};
}
vector<Pattern> comps(int n,int sum){if(n==0){if(sum==0)return {Pattern{}};return {};}vector<Pattern> res;for(int j=1;j<=sum-n+1;j++)for(auto p:comps(n-1,sum-j)){p.insert(p.begin(),j);res.push_back(p);}return res;}
V canon(V a){V b=a;for(int s:{1,-1})for(int inv:{1,-1})for(int r=0;r<5;r++){V x;for(int i=0;i<5;i++)x[i]=(12+inv*a[(r+s*i+5)%5])%12;b=min(b,x);}return b;}
vector<V> assignments(bool stepwise){vector<V> res;for(int x=0;x<248832;x++){V a;int y=x;bool ok=true;for(int i=0;i<5;i++){a[i]=y%12;y/=12;if(stepwise&&a[i]!=1&&a[i]!=2&&a[i]!=10&&a[i]!=11)ok=false;}if(ok&&a==canon(a))res.push_back(a);}return res;}
Pattern rot(Pattern p,int r){rotate(p.begin(),p.begin()+r,p.end());return p;}
Pattern neck(Pattern p){auto b=p;for(int r=1;r<(int)p.size();r++)b=min(b,rot(p,r));return b;}
template<class T> void out(const T&a){bool first=true;for(int x:a){if(!first)cout<<"-";cout<<x;first=false;}}
int main(int argc,char**argv){
 string mode=argc>1?argv[1]:"core";
 if(mode=="tritone"){Pattern p={1,1,1,1,1,1,6};for(int r=0;r<7;r++){assert(reaches({1,1,6,11,11},rot(p,r),36));}cout<<"All seven tritone rotations reach at least 36 steps on (1,1,6,11,11).\n";}
 if(mode=="witness"){int l=solve({1,2,10,10,10},{2,2,1,2,2,2,1},1000,true);cout<<"length,"<<l<<"\n";}
 if(mode=="grid_mean"){
  vector<pair<string,pair<V,Pattern>>> rows={
   {"Ionian",{{1,2,10,10,10},{2,2,1,2,2,2,1}}},
   {"Dorian",{{1,2,10,10,10},{2,1,2,2,2,1,2}}},
   {"Phrygian",{{1,2,10,10,10},{1,2,2,2,1,2,2}}},
   {"Lydian",{{1,2,10,10,10},{2,2,2,1,2,2,1}}},
   {"Mixolydian",{{1,2,10,10,10},{2,2,1,2,2,1,2}}},
   {"Aeolian",{{1,2,10,10,10},{2,1,2,2,1,2,2}}},
   {"Locrian",{{1,2,10,10,10},{1,2,2,1,2,2,2}}},
   {"Melodic minor",{{1,2,10,10,10},{2,1,2,2,2,2,1}}},
   {"Acoustic",{{1,2,10,10,10},{2,2,2,1,2,1,2}}},
   {"Altered",{{1,2,10,10,10},{1,2,1,2,2,2,2}}},
   {"Neapolitan major",{{1,2,10,10,10},{1,2,2,2,2,2,1}}},
   {"Whole-tone",{{1,2,10,10,10},{2,2,2,2,2,2}}},
   {"Octatonic M2",{{1,2,10,10,10},{1,2,1,2,1,2,1,2}}},
   {"Runner-up Ionian",{{1,2,2,11,10},{2,2,1,2,2,2,1}}}
  };
  cout<<"name,sum_L,seeds,mean_L\n";
  for(const auto&[nm,ap]:rows){auto[s,c]=grid_mean(ap.first,ap.second);cout<<nm<<","<<s<<","<<c<<","<<fixed<<setprecision(3)<<double(s)/c<<"\n";}
 }
 if(mode=="core"){cout<<"pattern,N,L,cap\n";for(int n=3;n<=12;n++)for(auto&p:comps(n,12)){int l=solve({1,2,10,10,10},p,1000);if(l==1000){cerr<<"Core cap reached; not an exact result\n";return 2;}out(p);cout<<","<<n<<","<<l<<",1000\n";}}
 if(mode=="diatonic"){
  Pattern p={2,2,1,2,2,2,1};cout<<"assignment,min_mode_L,ionian_L\n";for(auto a:assignments(false)){
   bool ok=true;for(int r=0;r<7;r++)if(solve(a,rot(p,r),7)<7){ok=false;break;}if(!ok)continue;
   int m=1000,ion=0;for(int r=0;r<7;r++){int l=solve(a,rot(p,r),1000);if(l==1000){cerr<<"Diatonic cap reached; not an exact result\n";return 2;}if(!r)ion=l;m=min(m,l);}out(a);cout<<","<<m<<","<<ion<<"\n";
  }
 }
 if(mode=="stepwise"||mode=="heptatonic"||mode=="heptatonic_threshold"||mode=="heptatonic_exact"){
  bool sw=mode=="stepwise";vector<Pattern> pats;for(int n=sw?6:7;n<=(sw?12:7);n++)for(auto p:comps(n,12))if(!sw||*max_element(p.begin(),p.end())<=2)pats.push_back(p);
  map<Pattern,pair<int,V>> maxmode,minmode;
  cout<<"assignment,necklace,all_modes_ge_threshold,any_mode_ge_threshold,"<<(mode=="heptatonic_exact"?"min_capped,max_capped":"min_threshold_marker,max_threshold_marker")<<"\n";
  for(auto a:assignments(sw)){
   array<bool,12> allowed{};for(int v:a)if(v)allowed[v]=allowed[12-v]=true;
   for(auto p:pats){if(p!=neck(p))continue;if(mode=="heptatonic_exact"&&find(p.begin(),p.end(),6)!=p.end())continue;bool ok=true;for(int v:p)if(!allowed[v])ok=false;if(!ok)continue;
    int cap=mode=="heptatonic_exact"?486:5*p.size();int low=cap,high=0;set<Pattern> modes;for(int r=0;r<(int)p.size();r++)modes.insert(rot(p,r));
    for(auto m:modes){int l=mode=="heptatonic_exact"?solve(a,m,cap):(reaches(a,m,cap)?cap:0);if(mode=="heptatonic_exact"&&l==cap){cerr<<"Heptatonic cap reached; not an exact result\n";return 2;}low=min(low,l);high=max(high,l);}
    out(a);cout<<",";out(p);cout<<","<<(low>=5*(int)p.size())<<","<<(high>=5*(int)p.size())<<","<<low<<","<<high<<"\n";
   }
  }
 }
}
