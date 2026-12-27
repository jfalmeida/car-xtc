#include <math.h>
#include <stdlib.h>
/* image sources, box cabin, rigid-sphere head. order up to `ord`; bins 0..nf-1 at df. TB: [ng][61] complex table over angle (3 deg), gi/gu: bin->table index/weight
   logr[6][2]: log reflection at 300 Hz and slope per unit lf (walls x0 x1 y0 y1 z0 z1) */
void img(int nf,double df,double c,const double*box,const double*logr,const double*lf,const double*TB,const int*gi,const double*gu,int ns,const double*src,const double*head,const double*ears,int ord,double*out){
 for(int s=0;s<ns;s++){ static double pos[3][400]; static int a0[3][400],a1[3][400]; int na[3];
  for(int k=0;k<3;k++){ double lo=box[2*k],L=box[2*k+1]-lo,p=src[3*s+k]; int m=0; for(int n=-ord;n<=ord;n++)for(int q=0;q<2;q++){int u=abs(n-q),v=abs(n); if(u+v<=ord){pos[k][m]=2*n*L+(q?2*lo-p:p);a0[k][m]=u;a1[k][m]=v;m++;}} na[k]=m;}
  for(int i=0;i<na[0];i++)for(int j=0;j<na[1];j++){int o2=a0[0][i]+a1[0][i]+a0[1][j]+a1[1][j]; if(o2>ord)continue; for(int l=0;l<na[2];l++){ if(o2+a0[2][l]+a1[2][l]>ord)continue;
   double v[3]={pos[0][i]-head[0],pos[1][j]-head[1],pos[2][l]-head[2]},d=sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
   int n[6]={a0[0][i],a1[0][i],a0[1][j],a1[1][j],a0[2][l],a1[2][l]}; double A=0,B=0; for(int w=0;w<6;w++){A+=n[w]*logr[2*w];B+=n[w]*logr[2*w+1];}
   if(A<-9)continue; double ph=-2*M_PI*df*d/c; double g[4096];
   #pragma GCC ivdep
   for(int k=0;k<nf;k++)g[k]=exp(A+B*lf[k])/d;
   for(int e=0;e<2;e++){ double t=acos(fmax(-1,fmin(1,(v[0]*ears[3*e]+v[1]*ears[3*e+1]+v[2]*ears[3*e+2])/d)))*180/M_PI/3; int k0=(int)t; if(k0>59)k0=59; double w=t-k0; double cr=1,ci=0,sr=cos(ph),si=sin(ph);
    double*o=out+2*(((long)s*2+e)*nf);
    for(int k=0;k<nf;k++){ const double*T0=TB+2*(gi[k]*61L+k0),*T1=T0+122; double u=gu[k]; double hr=(1-u)*((1-w)*T0[0]+w*T0[2])+u*((1-w)*T1[0]+w*T1[2]),hi=(1-u)*((1-w)*T0[1]+w*T0[3])+u*((1-w)*T1[1]+w*T1[3]);
     o[2*k]+=g[k]*(cr*hr-ci*hi);o[2*k+1]+=g[k]*(cr*hi+ci*hr); double x=cr*sr-ci*si;ci=cr*si+ci*sr;cr=x;} } }}}}
