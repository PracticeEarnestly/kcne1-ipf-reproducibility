#include <zlib.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <fstream>
#include <string>
#include <iostream>
// Read deposited filtered-cell count matrix once; no normalization or model fitting.
int main(int argc,char**argv){
 if(argc!=5)return 2; int target=atoi(argv[2]);std::vector<int> mt(100000,0);std::ifstream mi(argv[3]);int v;while(mi>>v)mt[v]=1;
 gzFile f=gzopen(argv[1],"rb");if(!f)return 3;char line[10000];gzgets(f,line,sizeof(line));gzgets(f,line,sizeof(line));long nr,nc;long long nz;sscanf(line,"%ld %ld %lld",&nr,&nc,&nz);
 std::vector<long long> total(nc+1),mito(nc+1),kc(nc+1);std::vector<long> genes(nc+1);const int N=1<<23;std::vector<unsigned char>buf(N);int n,field=0;long long num=0,trip[3],seen=0;
 while((n=gzread(f,buf.data(),N))>0){for(int i=0;i<n;i++){unsigned char c=buf[i];if(c>='0'&&c<='9')num=num*10+c-'0';else if(c==' '||c=='\n'||c=='\t'||c=='\r'){if(i>0 && (buf[i-1]==' '||buf[i-1]=='\n'||buf[i-1]=='\r'||buf[i-1]=='\t'))continue;trip[field++]=num;num=0;if(field==3){long r=trip[0],col=trip[1];long long x=trip[2];if(r<1||r>nr||col<1||col>nc||x<=0)return 4;total[col]+=x;genes[col]++;if(mt[r])mito[col]+=x;if(r==target)kc[col]+=x;seen++;field=0;}}}}
 gzclose(f);if(seen!=nz){std::cerr<<"entries mismatch "<<seen<<" "<<nz;return 5;}
 std::ofstream o(argv[4]);o<<"cell_index\tUMI_from_counts\tdetected_genes_from_counts\tmitochondrial_UMI\tKCNE1_UMI\n";for(long j=1;j<=nc;j++)o<<j-1<<'\t'<<total[j]<<'\t'<<genes[j]<<'\t'<<mito[j]<<'\t'<<kc[j]<<'\n';std::cout<<"PASS "<<nr<<" genes "<<nc<<" cells "<<seen<<" nonzero entries\n";
}
