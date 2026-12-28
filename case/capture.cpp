#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <vector>
#include <chrono>
#include <cstring>
#include <dispatch/dispatch.h>
using namespace std;
using V=float __attribute__((ext_vector_type(4)));
typedef float UV __attribute__((ext_vector_type(4),aligned(1)));
const int ex[]={0,1,-1,0,0,0,0,1,-1,1,-1,1,-1,1,-1,0,0,0,0};
const int ey[]={0,0,0,1,-1,0,0,1,-1,-1,1,0,0,0,0,1,-1,1,-1};
const int ez[]={0,0,0,0,0,1,-1,0,0,0,0,1,-1,-1,1,1,-1,-1,1};
constexpr float w(int i){return i==0?1.f/3:i<7?1.f/18:1.f/36;}
int nx,ny,nz,N,S,L,off[19],rev[19];float h,x0,U,tau,cs;
float *A,*B,*D,*avg;unsigned char *G;
struct Link{int a,b,part;float corr,mix,fac;int other;};
vector<Link> wall;
float eq(int i){float q=ex[i]*U;return w(i)*(3*q+4.5f*q*q-1.5f*U*U);}
void init(){
 FILE* f=fopen("config","r");fscanf(f,"%d%d%d%f%f",&nx,&ny,&nz,&h,&x0);fclose(f);
 S=nx*ny;N=S*nz;L=N+2*S+2*nx+16;
 A=(float*)calloc(19*L,4)+S+nx+8;B=(float*)calloc(19*L,4)+S+nx+8;
 avg=(float*)calloc(4*N,4);G=new unsigned char[N];f=fopen("grid.bin","rb");fread(G,1,N,f);fclose(f);
 D=(float*)calloc(nx,4);
 for(int x=0;x<nx;x++){float s=max({0.f,1.f-x*h/1.8f,1.f-(nx-1-x)*h/2.4f});D[x]=s*s*.08f;if(x==0||x==nx-1)D[x]=1;}
 for(int i=0;i<19;i++){
  off[i]=ex[i]+nx*ey[i]+S*ez[i];rev[i]=i?i+(i%2?1:-1):0;
  fill(A+i*L,A+i*L+N,eq(i));
 }
 FILE *qfile=fopen("q.bin","rb"); if(!qfile)abort();
 for(int p=0;p<N;p++)if(!G[p]){
  int x=p%nx,z=p/S;
  for(int i=1;i<19;i++){
   int t=p-off[i];if(t<0||t>=N||!G[t])continue;
   float q; if(fread(&q,4,1,qfile)!=1)abort();
   int nb=p+off[i]; if(q<.5f&&(nb<0||nb>=N||G[nb]))q=.5f;
   int other=q<.5f?rev[i]*L+nb:i*L+p;
   float fac=q<.5f?1.f:.5f/q;
   float mix=q<.5f?2*q:fac;
   int id=G[t];float vx=0,vz=0;
   if(id>=2){float xc=id<=3?.838f:3.401f;
    vx=-U*((z+.5f-q*ez[i])*h-.3006f)/.2946f;
    vz=U*(x0+(x-q*ex[i])*h-xc)/.2946f;}
   wall.push_back({i*L+t,rev[i]*L+p,id,6*w(i)*(ex[i]*vx+ez[i]*vz),mix,fac,other});
  }
 }
 if(fgetc(qfile)!=EOF)abort(); fclose(qfile);
 printf("nodes %d links %zu tau %.8f U %.5f\n",N,wall.size(),tau,U);
}
void step(bool sample){
 auto a=A,b=B;
 // Moving road, specular top. Periodic y wrapping is applied in the streaming offsets.
 dispatch_apply(5,DISPATCH_APPLY_AUTO,^(size_t k){
  int i=(int[]){5,11,14,15,18}[k];
  int j=(int[]){6,13,12,17,16}[k];
  for(int p=0;p<S;p++){
   // Flux-balanced diffuse reflection at the moving plane.
   // Match incoming mass flux and emit populations at the prescribed tangential speed.
   float dw=6*(a[6*L+p]+a[12*L+p]+a[13*L+p]+a[16*L+p]+a[17*L+p]);
   a[i*L+p-S]=eq(i)+dw*(w(i)+eq(i));
   int q=N-S+p;
   int src=q-off[j]-S;if(src<N-S)src+=S;if(src>=N)src-=S; a[j*L+q+S]=a[i*L+src];
  }
 });
 dispatch_apply(nz*4,DISPATCH_APPLY_AUTO,^(size_t chunk){
  int z=chunk/4;int y0=ny*(chunk%4)/4,y1=ny*(1+chunk%4)/4;
  int shift[19];
  for(int y=y0;y<y1;y++){
   for(int i=0;i<19;i++){
    int sy=y-ey[i];shift[i]=i*L-off[i];
    if(z-ez[i]>=0&&z-ez[i]<nz)shift[i]+=sy<0?S:sy>=ny?-S:0;else shift[i]=i*L-ez[i]*S;
   }
   for(int x=0;x<nx;x+=4){
    int p=z*S+y*nx+x;
    V f[19];
    #pragma clang loop unroll(full)
    for(int i=0;i<19;i++)f[i]=*(UV*)(a+shift[i]+p);
    V X=f[1]-f[2]+(f[7]-f[8])+(f[9]-f[10])+(f[11]-f[12])+(f[13]-f[14]);
    V Y=f[3]-f[4]+(f[7]-f[8])-(f[9]-f[10])+(f[15]-f[16])+(f[17]-f[18]);
    V Z=f[5]-f[6]+(f[11]-f[12])-(f[13]-f[14])+(f[15]-f[16])-(f[17]-f[18]);
    V ab=f[7]+f[8],ac=f[9]+f[10],bc=f[11]+f[12],bd=f[13]+f[14],cd=f[15]+f[16],ce=f[17]+f[18];
    V r=f[0]+(f[1]+f[2])+(f[3]+f[4])+(f[5]+f[6])+(ab+ac)+(bc+bd)+(cd+ce);
    V inv=1.f/(1.f+r);
    V xx=X*X*inv,yy=Y*Y*inv,zz=Z*Z*inv,xy=X*Y*inv,xz=X*Z*inv,yz=Y*Z*inv;
    V px=f[1]+f[2]+ab+ac+bc+bd-r/3.f-xx,py=f[3]+f[4]+ab+ac+cd+ce-r/3.f-yy,pz=f[5]+f[6]+bc+bd+cd+ce-r/3.f-zz;
    V pxy=ab-ac-xy,pxz=bc-bd-xz,pyz=cd-ce-yz;
    V norm=px*px+py*py+pz*pz+2.f*(pxy*pxy+pxz*pxz+pyz*pyz);
    V omega=1.f-2.f/(tau+__builtin_elementwise_sqrt(tau*tau+25.45584f*cs*cs*__builtin_elementwise_sqrt(norm)*inv));
    V bulk=(px+py+pz)/3.f;px-=bulk;py-=bulk;pz-=bulk;
    xx+=omega*px;yy+=omega*py;zz+=omega*pz;xy+=omega*pxy;xz+=omega*pxz;yz+=omega*pyz;
    V base=r-1.5f*(xx+yy+zz);
    V d=*(UV*)(D+x);
    #pragma clang loop unroll(full)
    for(int i=0;i<19;i++){
     V v=base+3.f*(ex[i]*X+ey[i]*Y+ez[i]*Z)+4.5f*(ex[i]*ex[i]*xx+ey[i]*ey[i]*yy+ez[i]*ez[i]*zz+2.f*(ex[i]*ey[i]*xy+ex[i]*ez[i]*xz+ey[i]*ez[i]*yz));
     V out=w(i)*v;
     *(UV*)(b+i*L+p)=out+d*(eq(i)-out);
    }
    if(sample){
     *(UV*)(avg+p)+=X*inv;*(UV*)(avg+p+N)+=Y*inv;*(UV*)(avg+p+2*N)+=Z*inv;*(UV*)(avg+p+3*N)+=r;
    }
   }
  }
 });
 swap(A,B);
}
int main(int argc,char**v){
 if(argc!=7){fprintf(stderr,"usage: lbm steps start ulat tau Cs ramp_steps\n");return 1;}
 int ramp=atoi(v[6]);
 int steps=atoi(v[1]),start=atoi(v[2]);U=atof(v[3]);tau=atof(v[4]);cs=atof(v[5]);init();
 // Distribute 10 g/s of air evenly over the final fluid layer of the two ports.
 vector<int> sinks;
 for(int z=9;z<=11;z++)for(int y=66;y<=69;y++){
   int p=z*S+y*nx+78;
   if(G[p]||G[p-1]||!G[p+1])abort();
   sinks.push_back(p);
 }
 double dt=h*U/13.4112;
 double massFraction=.010*dt/(1.225*h*h*h*sinks.size());
 FILE* logQ=fopen("extraction.csv","w");fprintf(logQ,"step,kg_s\n");
 FILE *slice=fopen("slice.bin","wb"); static float vel[2][50][140][3];
 auto t0=chrono::steady_clock::now();int n=0;
 FILE* hist=fopen("history.csv","w");fprintf(hist,"step,Fx,Fy,Fz,bodyFx,frontPlusFx,frontMinusFx,rearPlusFx,rearMinusFx\n");
 for(int t=1;t<=steps;t++){
  double F[6][3]={};
  double startup=t<ramp?.5*(1.+cos(M_PI*t/ramp)):0.;
  for(auto l:wall){
   float f=A[l.b];
   int i=(l.a+S+nx+8)/L;
   float corr=l.corr*(1.-startup)+startup*6*w(i)*ex[i]*U;
   A[l.a]=l.mix*f+(1-l.mix)*A[l.other]+l.fac*corr;
   double j=-f-A[l.a];
   F[l.part][0]+=j*ex[i];F[l.part][1]+=j*ey[i];F[l.part][2]+=j*ez[i];
  }
  for(int j=0;j<3;j++)for(int k=1;k<=5;k++)F[0][j]+=F[k][j];
  double scale=1.225*pow(13.4112*h/U,2);
  fprintf(hist,"%d",t);for(int j=0;j<3;j++)fprintf(hist,",%.7g",F[0][j]*scale);for(int k=1;k<=5;k++)fprintf(hist,",%.7g",F[k][0]*scale);fprintf(hist,"\n");
  bool sample=t>=start&&t%5==0;step(sample);n+=sample;
  // Zero-momentum sink. Remove the target density increment in proportion to weights.
  double dm=0;
  for(int p:sinks)for(int i=0;i<19;i++){
    float old=A[p+i*L];A[p+i*L]-=w(i)*massFraction*(1.-startup);
    dm+=old-A[p+i*L];
  }
  fprintf(logQ,"%d,%.10g\n",t,dm*1.225*h*h*h/dt);
  if(t%20==19||t%20==0){
   for(int iz=0;iz<2;iz++)for(int y=43;y<93;y++)for(int x=57;x<197;x++){
    int p=(iz?5:2)*S+y*nx+x;
    float r=1.,u=0.,v=0.,w1=0.;
    if(!G[p])for(int l=0;l<19;l++){
     float f=A[l*L+p];r+=f;u+=ex[l]*f;v+=ey[l]*f;w1+=ez[l]*f;
    }
    float *out=vel[iz][y-43][x-57];
    if(t%20)out[0]=out[1]=out[2]=0;
    float a=.5f*13.4112f/(U*r);out[0]+=u*a;out[1]+=v*a;out[2]+=w1*a;
   }
   if(t%20==0)for(int z=0;z<2;z++)for(int y=1;y<=48;y++)for(int x=1;x<=138;x++){
    float *u=vel[z][y][x];float om=(vel[z][y][x+1][1]-vel[z][y][x-1][1]-vel[z][y+1][x][0]+vel[z][y-1][x][0])/(2*h);
    fwrite(u,4,3,slice);fwrite(&om,4,1,slice);
   }
  }
  if(t%100==0||t==steps){
   double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
   printf("%d %.1fs %.1f MLUPS Fx %.3f Fz %.3f\n",t,sec,N*1.e-6*t/sec,F[0][0]*scale,F[0][2]*scale);fflush(stdout);fflush(hist);
   if(!(abs(F[0][0]*scale)<1.e5))return 2;
  }
 }
 if(n){for(int i=0;i<4*N;i++)avg[i]=G[i%N]?0:avg[i]/n;FILE* fp=fopen("mean.bin","wb");fwrite(avg,4,4*N,fp);fclose(fp);}
}
