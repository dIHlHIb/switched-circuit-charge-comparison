#pragma once
// Reads the certificate the checker dumps: tile enclosures of charge and current
// (binary) and the faces p.z < K + A (text). Shares no code with src/.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
struct TileD{double z[2][2],f[2][2];};           // [node][lo/hi]
struct FaceD{double a,b,l,k,cap;};
struct Cert{int n;double V,w,org[2],B,ini[2][2];std::vector<double> xl,xh;std::vector<TileD> t;std::vector<FaceD> p;
 Cert(std::string prefix){FILE*f=fopen((prefix+".grid").c_str(),"rb");if(!f){puts("no grid file");exit(2);}double h[8];size_t r=fread(h,8,8,f);n=h[0];V=h[1];w=h[2];org[0]=h[3];org[1]=h[4];B=h[6];
  r=fread(ini,8,4,f);xl.resize(n);xh.resize(n);for(int i=0;i<n;i++){double y[2];r=fread(y,8,2,f);xl[i]=y[0];xh[i]=y[1];}
  t.resize(n*n);r=fread(t.data(),sizeof(TileD),n*n,f);if(r!=size_t(n*n)){puts("short");exit(1);}fclose(f);
  f=fopen((prefix+".faces").c_str(),"r");if(!f){puts("no faces file");exit(2);}FaceD q;while(fscanf(f,"%lf %lf %lf %lf %lf",&q.a,&q.b,&q.l,&q.k,&q.cap)==5)p.push_back(q);fclose(f);}
};
