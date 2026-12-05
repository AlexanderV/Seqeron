#include <algorithm>
#include <cstdio>
#include <vector>
#include <cstdlib>
using namespace std;
int main(int argc,char**argv){ srand(atoi(argv[1])); int n=atoi(argv[2]); int m=atoi(argv[3]);
 vector<pair<int,int>> v; for(int i=0;i<n;i++) v.push_back({rand()%m,i});
 sort(v.begin(),v.end(),[](const pair<int,int>&a,const pair<int,int>&b){return a.first>b.first;});
 for(auto&p:v) printf("%d:%d ",p.first,p.second); printf("\n"); }
