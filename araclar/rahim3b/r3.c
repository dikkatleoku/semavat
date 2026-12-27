// küre ve üçgenlerden oluşan sahneyi yazılımla çizer: gölge haritası, iki ölçekli ortam gölgesi, yüzey altı ışık, sis, alan derinliği
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
#define MIN(a,b) ((a)<(b)?(a):(b))
#define MAX(a,b) ((a)>(b)?(a):(b))
#define CL(x,a,b) MIN(b,MAX(a,x))
typedef struct{int tip,n,nt;float*x;float*nr;uint8_t*c;int*t;}Cisim;           // tip 0 küre: x=xyzr ; tip 1 ağ: x=xyz, nr=normal
typedef struct{int id;float m[12];float renk[4];float isik;int bayrak;}Ornek;   // renk: rgb çarpanı, [3]: beyaza/boyaya karışım; bayrak 1: kesme düzlemi
typedef struct{float R[9],T[3],f,cx,cy;int w,h;float kes[4];                    // görünüm: v=R*p+T, z ileri
 float L[3],Lr[3];float lc[3],gok[3],yer[3];float sis[3],sis2[3];float z0,zl;float odak,aci,cocmax;
 float gm[3],gr;int gs;float vm[3],vb;int vn;float ao_r,ao_g,vao_g,sss,sssr[3],spec,poz,makro,kesk;}Kam;
static Cisim C[4096];static int nc=0;
int add_sph(int n,const float*x,const uint8_t*c){Cisim*q=C+nc;q->tip=0;q->n=n;q->x=malloc(16l*n);memcpy(q->x,x,16l*n);q->c=malloc(4l*n);memcpy(q->c,c,4l*n);return nc++;}
int add_mesh(int n,const float*x,const float*nr,const uint8_t*c,int nt,const int*t){Cisim*q=C+nc;q->tip=1;q->n=n;q->nt=nt;q->x=malloc(12l*n);memcpy(q->x,x,12l*n);q->nr=malloc(12l*n);memcpy(q->nr,nr,12l*n);q->c=malloc(4l*n);memcpy(q->c,c,4l*n);q->t=malloc(12l*nt);memcpy(q->t,t,12l*nt);return nc++;}
void upd(int id,const float*x){Cisim*q=C+id;memcpy(q->x,x,(q->tip?12l:16l)*q->n);}
void updn(int id,const float*x){Cisim*q=C+id;memcpy(q->nr,x,12l*q->n);}
static float*Z=0,*S=0,*V=0,*V1=0,*tmpv=0;static float*N=0;static uint8_t*A=0;static uint16_t*O=0;static size_t cZ=0,cS=0,cV=0;
static float*tx=0;static size_t ctx=0;
static inline void app(const float*m,const float*p,float*o){o[0]=m[0]*p[0]+m[1]*p[1]+m[2]*p[2]+m[3];o[1]=m[4]*p[0]+m[5]*p[1]+m[6]*p[2]+m[7];o[2]=m[8]*p[0]+m[9]*p[1]+m[10]*p[2]+m[11];}
static void carp(const float*a,const float*b,float*o){for(int i=0;i<3;i++){for(int j=0;j<4;j++)o[i*4+j]=a[i*4]*b[j]+a[i*4+1]*b[4+j]+a[i*4+2]*b[8+j]+(j==3?a[i*4+3]:0);}}
#define BANT 24
// golge=1: paralel izdüşüm, yalnız derinlik
static void ciz(const Ornek*in,int ni,const float*Mv,float f,float cx,float cy,int w,int h,int golge,const float*kes,float*zb,float olc0){
 for(int k=0;k<ni;k++){const Ornek*I=in+k;const Cisim*q=C+I->id;if(golge&&(I->bayrak&2))continue;float M[12];carp(Mv,I->m,M);float olc=sqrtf(I->m[0]*I->m[0]+I->m[4]*I->m[4]+I->m[8]*I->m[8]);
  if((size_t)q->n*4>ctx){ctx=q->n*4l+1000;tx=realloc(tx,ctx*4);}
  int kesik=(I->bayrak&1);
  if(q->tip==0){
   #pragma omp parallel for schedule(static)
   for(int i=0;i<q->n;i++){float o[3];const float*p=q->x+4*i;float r=p[3]*olc;if(kesik){float g[3];app(I->m,p,g);if(g[0]*kes[0]+g[1]*kes[1]+g[2]*kes[2]>kes[3])r=0;}
    app(M,p,o);float z=o[2];if(golge){tx[4*i]=o[0]*f+cx;tx[4*i+1]=o[1]*f+cy;tx[4*i+2]=z;tx[4*i+3]=r;}else{if(z<olc0){tx[4*i+3]=0;continue;}float s=f/z;tx[4*i]=o[0]*s+cx;tx[4*i+1]=o[1]*s+cy;tx[4*i+2]=z;tx[4*i+3]=r;}}
   #pragma omp parallel for schedule(dynamic,1)
   for(int b=0;b<BANT;b++){int y0=(long)h*b/BANT,y1=(long)h*(b+1)/BANT;
    for(int i=0;i<q->n;i++){float r=tx[4*i+3];if(r<=0)continue;float x=tx[4*i],y=tx[4*i+1],z=tx[4*i+2];float s=golge?f:f/z;float pr=r*s;
     if(y+pr<y0||y-pr>=y1||x+pr<0||x-pr>=w)continue;
     if(pr<0.71f)pr=0.71f;int ya=MAX(y0,(int)ceilf(y-pr-.5f)),yb=MIN(y1-1,(int)floorf(y+pr-.5f));float ip=1/pr;
     for(int yy=ya;yy<=yb;yy++){float dy=(yy+.5f-y)*ip;float e=1-dy*dy;if(e<0)continue;float hw=sqrtf(e)*pr;int xa=MAX(0,(int)ceilf(x-hw-.5f)),xb=MIN(w-1,(int)floorf(x+hw-.5f));
      float*zr=zb+(size_t)yy*w;for(int xx=xa;xx<=xb;xx++){float dx=(xx+.5f-x)*ip;float nz=e-dx*dx;nz=nz>0?sqrtf(nz):0;float zz=z-nz*r;
       if(zz<zr[xx]){zr[xx]=zz;if(!golge){size_t j=(size_t)yy*w+xx;N[3*j]=dx;N[3*j+1]=dy;N[3*j+2]=-nz;memcpy(A+4*j,q->c+4*i,4);O[j]=k+1;}}}}}}
  }else{
   #pragma omp parallel for schedule(static)
   for(int i=0;i<q->n;i++){float o[3];app(M,q->x+3*i,o);float z=o[2];if(golge){tx[4*i]=o[0]*f+cx;tx[4*i+1]=o[1]*f+cy;tx[4*i+2]=z;tx[4*i+3]=1;}else if(z<olc0){tx[4*i+3]=0;}else{float s=f/z;tx[4*i]=o[0]*s+cx;tx[4*i+1]=o[1]*s+cy;tx[4*i+2]=z;tx[4*i+3]=1/z;}
     if(kesik){float g[3];app(I->m,q->x+3*i,g);if(g[0]*kes[0]+g[1]*kes[1]+g[2]*kes[2]>kes[3])tx[4*i+3]=0;}}
   #pragma omp parallel for schedule(dynamic,1)
   for(int b=0;b<BANT;b++){int y0=(long)h*b/BANT,y1=(long)h*(b+1)/BANT;
    for(int i=0;i<q->nt;i++){const int*t=q->t+3*i;const float*a=tx+4l*t[0],*bb=tx+4l*t[1],*c=tx+4l*t[2];if(a[3]<=0||bb[3]<=0||c[3]<=0)continue;
     float mny=MIN(a[1],MIN(bb[1],c[1])),mxy=MAX(a[1],MAX(bb[1],c[1]));if(mxy<y0||mny>=y1)continue;float mnx=MIN(a[0],MIN(bb[0],c[0])),mxx=MAX(a[0],MAX(bb[0],c[0]));if(mxx<0||mnx>=w)continue;
     float D=(bb[0]-a[0])*(c[1]-a[1])-(bb[1]-a[1])*(c[0]-a[0]);if(fabsf(D)<1e-9f)continue;float iD=1/D;
     int ya=MAX(y0,(int)ceilf(mny-.5f)),yb=MIN(y1-1,(int)floorf(mxy-.5f)),xa=MAX(0,(int)ceilf(mnx-.5f)),xb=MIN(w-1,(int)floorf(mxx-.5f));
     for(int yy=ya;yy<=yb;yy++){float py=yy+.5f;for(int xx=xa;xx<=xb;xx++){float px=xx+.5f;
       float u=((px-a[0])*(c[1]-a[1])-(py-a[1])*(c[0]-a[0]))*iD,v=((bb[0]-a[0])*(py-a[1])-(bb[1]-a[1])*(px-a[0]))*iD,ww=1-u-v;if(u<0||v<0||ww<0)continue;
       float zz;if(golge)zz=ww*a[2]+u*bb[2]+v*c[2];else zz=1/(ww*a[3]+u*bb[3]+v*c[3]);
       float*zr=zb+(size_t)yy*w+xx;if(zz<*zr){*zr=zz;if(!golge){size_t j=(size_t)yy*w+xx;float wa=ww*a[3]*zz,wu=u*bb[3]*zz,wv=v*c[3]*zz;
         const float*n0=q->nr+3l*t[0],*n1=q->nr+3l*t[1],*n2=q->nr+3l*t[2];float n[3],o[3];for(int e=0;e<3;e++)n[e]=wa*n0[e]+wu*n1[e]+wv*n2[e];
         o[0]=M[0]*n[0]+M[1]*n[1]+M[2]*n[2];o[1]=M[4]*n[0]+M[5]*n[1]+M[6]*n[2];o[2]=M[8]*n[0]+M[9]*n[1]+M[10]*n[2];
         float X=(px-cx)*zz/f,Y=(py-cy)*zz/f;float l=1/sqrtf(o[0]*o[0]+o[1]*o[1]+o[2]*o[2]+1e-20f);if(o[0]*X+o[1]*Y+o[2]*zz>0)l=-l;
         N[3*j]=o[0]*l;N[3*j+1]=o[1]*l;N[3*j+2]=o[2]*l;const uint8_t*c0=q->c+4l*t[0],*c1=q->c+4l*t[1],*c2=q->c+4l*t[2];for(int e=0;e<4;e++)A[4*j+e]=(uint8_t)(wa*c0[e]+wu*c1[e]+wv*c2[e]+.5f);O[j]=k+1;}}}}}}
  }}}
static inline float ornV(const float*v,int n,float x,float y,float z){x=CL(x,0,n-1.001f);y=CL(y,0,n-1.001f);z=CL(z,0,n-1.001f);int i=x,j=y,k=z;x-=i;y-=j;z-=k;const float*p=v+((size_t)k*n+j)*n+i;size_t n2=(size_t)n*n;
 float a=p[0]+(p[1]-p[0])*x,b=p[n]+(p[n+1]-p[n])*x,c=p[n2]+(p[n2+1]-p[n2])*x,d=p[n2+n]+(p[n2+n+1]-p[n2+n])*x;a+=(b-a)*y;c+=(d-c)*y;return a+(c-a)*z;}
static void bul(float*v,float*t,int n,int r){                                   // kutu bulanıklaştırma, üç eksen
 size_t n2=(size_t)n*n;float ir=1.f/(2*r+1);for(int e=0;e<3;e++){size_t st=e==0?1:e==1?n:n2;
  #pragma omp parallel for schedule(static)
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){size_t o=e==0?a*n2+(size_t)b*n:e==1?a*n2+b:(size_t)a*n+b;float s=0;for(int i=0;i<=r;i++)s+=v[o+st*i];for(int i=0;i<n;i++){t[o+st*i]=s*ir;if(i+r+1<n)s+=v[o+st*(i+r+1)];if(i-r>=0)s-=v[o+st*(i-r)];}}
  memcpy(v,t,n2*n*4);}}
// çıkış: w*h*4 float (rgb doğrusal, derinlik) ; ss: kenar yumuşatma katsayısı
void render(const Ornek*in,int ni,const Kam*K,int ss,float*out,float*glow){
 int w=K->w*ss,h=K->h*ss;size_t np=(size_t)w*h;if(np>cZ){cZ=np;Z=realloc(Z,np*4);N=realloc(N,np*12);A=realloc(A,np*4);O=realloc(O,np*2);}
 #pragma omp parallel for
 for(size_t i=0;i<np;i++){Z[i]=1e30f;O[i]=0;}
 float Mv[12]={K->R[0],K->R[1],K->R[2],K->T[0],K->R[3],K->R[4],K->R[5],K->T[1],K->R[6],K->R[7],K->R[8],K->T[2]};
 ciz(in,ni,Mv,K->f*ss,K->cx*ss,K->cy*ss,w,h,0,K->kes,Z,K->f*1e-4f+1);
 // gölge haritası: ışık yönünde paralel izdüşüm (dünya koordinatında)
 int gs=K->gs;size_t ng=(size_t)gs*gs;if(ng>cS){cS=ng;S=realloc(S,ng*4);}
 #pragma omp parallel for
 for(size_t i=0;i<ng;i++)S[i]=1e30f;
 float l[3]={-K->L[0],-K->L[1],-K->L[2]},a[3],b[3];float up[3]={0,0,1};if(fabsf(l[2])>.9f){up[1]=1;up[2]=0;}
 a[0]=up[1]*l[2]-up[2]*l[1];a[1]=up[2]*l[0]-up[0]*l[2];a[2]=up[0]*l[1]-up[1]*l[0];float il=1/sqrtf(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);for(int e=0;e<3;e++)a[e]*=il;b[0]=l[1]*a[2]-l[2]*a[1];b[1]=l[2]*a[0]-l[0]*a[2];b[2]=l[0]*a[1]-l[1]*a[0];
 float Ms[12];for(int e=0;e<3;e++){Ms[e]=a[e];Ms[4+e]=b[e];Ms[8+e]=l[e];}for(int r=0;r<3;r++)Ms[r*4+3]=-(Ms[r*4]*K->gm[0]+Ms[r*4+1]*K->gm[1]+Ms[r*4+2]*K->gm[2]);
 float fs=gs*.5f/K->gr;ciz(in,ni,Ms,fs,gs*.5f,gs*.5f,gs,gs,1,K->kes,S,0);
 // yoğunluk hacmi: büyük ölçekli ortam gölgesi
 int vn=K->vn;size_t nv=(size_t)vn*vn*vn;if(nv>cV){cV=nv;V=realloc(V,nv*4);V1=realloc(V1,nv*4);tmpv=realloc(tmpv,nv*4);}memset(V,0,nv*4);float iv=vn/(2*K->vb),hv=1/(iv*iv*iv);
 for(int k=0;k<ni;k++){const Ornek*I=in+k;const Cisim*q=C+I->id;if(I->bayrak&2)continue;float olc=sqrtf(I->m[0]*I->m[0]+I->m[4]*I->m[4]+I->m[8]*I->m[8]);
  if(q->tip==0){for(int i=0;i<q->n;i++){const float*p=q->x+4*i;float g[3];app(I->m,p,g);if((I->bayrak&1)&&g[0]*K->kes[0]+g[1]*K->kes[1]+g[2]*K->kes[2]>K->kes[3])continue;
    int x=(g[0]-K->vm[0]+K->vb)*iv,y=(g[1]-K->vm[1]+K->vb)*iv,z=(g[2]-K->vm[2]+K->vb)*iv;if(x<0||y<0||z<0||x>=vn||y>=vn||z>=vn)continue;float r=p[3]*olc;V[((size_t)z*vn+y)*vn+x]+=4.8f*r*r*r;}}
  else for(int i=0;i<q->nt;i++){const int*t=q->t+3*i;const float*p0=q->x+3l*t[0],*p1=q->x+3l*t[1],*p2=q->x+3l*t[2];float m[3]={(p0[0]+p1[0]+p2[0])/3,(p0[1]+p1[1]+p2[1])/3,(p0[2]+p1[2]+p2[2])/3},g[3];app(I->m,m,g);
    int x=(g[0]-K->vm[0]+K->vb)*iv,y=(g[1]-K->vm[1]+K->vb)*iv,z=(g[2]-K->vm[2]+K->vb)*iv;if(x<0||y<0||z<0||x>=vn||y>=vn||z>=vn)continue;
    float u0=p1[0]-p0[0],u1=p1[1]-p0[1],u2=p1[2]-p0[2],w0=p2[0]-p0[0],w1=p2[1]-p0[1],w2=p2[2]-p0[2];float c0=u1*w2-u2*w1,c1=u2*w0-u0*w2,c2=u0*w1-u1*w0;V[((size_t)z*vn+y)*vn+x]+=.5f*sqrtf(c0*c0+c1*c1+c2*c2)*olc*olc/iv;}}
 #pragma omp parallel for
 for(size_t i=0;i<nv;i++)V[i]=MIN(1.f,V[i]/hv);
 bul(V,tmpv,vn,1);memcpy(V1,V,nv*4);bul(V1,tmpv,vn,2);bul(V1,tmpv,vn,3);
 // ekran uzayı ortam gölgesi (yarı çözünürlük)
 int hw=w/2,hh=h/2;static float*ao=0,*ao2=0;static size_t cao=0;if((size_t)hw*hh>cao){cao=(size_t)hw*hh;ao=realloc(ao,cao*4);ao2=realloc(ao2,cao*4);}float F=K->f*ss;
 #pragma omp parallel for schedule(dynamic,8)
 for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){size_t j=(size_t)(2*y)*w+2*x;float z=Z[j];if(z>1e29f){ao[(size_t)y*hw+x]=1;continue;}
  float P[3]={(2*x+.5f-K->cx*ss)*z/F,(2*y+.5f-K->cy*ss)*z/F,z};const float*n=N+3*j;float rad=K->ao_r,pr=rad*F/z;if(pr>90)pr=90;if(pr<2){ao[(size_t)y*hw+x]=1;continue;}float aa=(float)(((x*7+y*13)^(x*y*3+y))&15)/16*6.2832f,s=0;const int NS=18;
  for(int i=0;i<NS;i++){float al=(i+.5f)/NS,th=al*7*6.2832f+aa;int xx=2*x+(int)(cosf(th)*al*pr),yy=2*y+(int)(sinf(th)*al*pr);if(xx<0||yy<0||xx>=w||yy>=h)continue;float zz=Z[(size_t)yy*w+xx];if(zz>1e29f)continue;
   float v0=(xx+.5f-K->cx*ss)*zz/F-P[0],v1=(yy+.5f-K->cy*ss)*zz/F-P[1],v2=zz-P[2];float vv=v0*v0+v1*v1+v2*v2,vnn=v0*n[0]+v1*n[1]+v2*n[2];float f=rad*rad-vv;if(f>0){f=f/(rad*rad);s+=f*f*f*MAX(0,(vnn-.04f*rad))/(sqrtf(vv)+.05f*rad);}}
  ao[(size_t)y*hw+x]=MAX(0.f,1-K->ao_g*s*2.6f/NS);}
 for(int e=0;e<2;e++){float*s=e?ao2:ao,*d=e?ao:ao2;
  #pragma omp parallel for schedule(static)
  for(int y=0;y<hh;y++)for(int x=0;x<hw;x++){float z=Z[(size_t)(2*y)*w+2*x],t=0,ww=0;for(int i=-2;i<=2;i++){int xx=e?x:CL(x+i,0,hw-1),yy=e?CL(y+i,0,hh-1):y;float zz=Z[(size_t)(2*yy)*w+2*xx];float g=fabsf(zz-z)<K->ao_r*.6f?1:0;t+=g*s[(size_t)yy*hw+xx];ww+=g;}d[(size_t)y*hw+x]=ww>0?t/ww:s[(size_t)y*hw+x];}}
 // aydınlatma, örnekleri birleştirme
 float ig=1.f/(ss*ss);static const float pd[16][2]={{-.94f,-.40f},{.94f,-.77f},{-.09f,-.93f},{.34f,.29f},{-.92f,.46f},{-.82f,-.88f},{-.38f,.28f},{.97f,.76f},{.44f,-.98f},{.54f,-.47f},{-.26f,-.42f},{.79f,.19f},{-.24f,.997f},{-.81f,.91f},{.2f,.79f},{.14f,-.14f}};
 #pragma omp parallel for schedule(dynamic,4)
 for(int Y=0;Y<K->h;Y++)for(int X=0;X<K->w;X++){float c[3]={0,0,0},gl[3]={0,0,0},zt=0;int kz=0;float zmn=1e30f;
  float dx=(X-K->w*.5f)/K->w,dy=(Y-K->h*.5f)/K->h;float mr=exp(-(dx*dx*3.2f+dy*dy*3.4f));float bg[3];for(int e=0;e<3;e++)bg[e]=K->sis2[e]+(K->sis[e]-K->sis2[e])*mr;
  for(int sy=0;sy<ss;sy++)for(int sx=0;sx<ss;sx++){int x=X*ss+sx,y=Y*ss+sy;size_t j=(size_t)y*w+x;float z=Z[j];if(z>1e29f){for(int e=0;e<3;e++)c[e]+=bg[e];continue;}
   const Ornek*I=in+O[j]-1;float v[3]={(x+.5f-K->cx*ss)*z/F,(y+.5f-K->cy*ss)*z/F,z};float p[3],n[3],q[3]={v[0]-K->T[0],v[1]-K->T[1],v[2]-K->T[2]};const float*nn=N+3*j;
   for(int e=0;e<3;e++){p[e]=K->R[e]*q[0]+K->R[3+e]*q[1]+K->R[6+e]*q[2];n[e]=K->R[e]*nn[0]+K->R[3+e]*nn[1]+K->R[6+e]*nn[2];}
   // büyük ölçekli normal ve ortam gölgesi
   float gx=(p[0]-K->vm[0]+K->vb)*iv-.5f,gy=(p[1]-K->vm[1]+K->vb)*iv-.5f,gz=(p[2]-K->vm[2]+K->vb)*iv-.5f;float ne[3]={n[0],n[1],n[2]};float vao=1;
   if(gx>1&&gy>1&&gz>1&&gx<vn-2&&gy<vn-2&&gz<vn-2){
    float d0=ornV(V1,vn,gx-1.5f,gy,gz)-ornV(V1,vn,gx+1.5f,gy,gz),d1=ornV(V1,vn,gx,gy-1.5f,gz)-ornV(V1,vn,gx,gy+1.5f,gz),d2=ornV(V1,vn,gx,gy,gz-1.5f)-ornV(V1,vn,gx,gy,gz+1.5f);float gl2=sqrtf(d0*d0+d1*d1+d2*d2);
    float km=K->makro*CL(gl2*14,0,1)/(gl2+1e-6f);ne[0]+=km*d0;ne[1]+=km*d1;ne[2]+=km*d2;float t=1/sqrtf(ne[0]*ne[0]+ne[1]*ne[1]+ne[2]*ne[2]+1e-9f);ne[0]*=t;ne[1]*=t;ne[2]*=t;
    float oc=0;oc+=.8f*ornV(V,vn,gx+ne[0]*2.2f,gy+ne[1]*2.2f,gz+ne[2]*2.2f);oc+=1.0f*ornV(V1,vn,gx+ne[0]*5,gy+ne[1]*5,gz+ne[2]*5);oc+=.9f*ornV(V1,vn,gx+ne[0]*10,gy+ne[1]*10,gz+ne[2]*10);vao=expf(-K->vao_g*oc);}
   float aoo=ao[(size_t)MIN(hh-1,y/2)*hw+MIN(hw-1,x/2)]*vao;
   // gölge ve yüzey altı ışık
   float sp[3];app(Ms,p,sp);float su=sp[0]*fs+gs*.5f,sv=sp[1]*fs+gs*.5f,gol=0,kal=0;float ps=K->kesk;int say=0;for(int i=0;i<16;i++){int xx=su+pd[i][0]*ps,yy=sv+pd[i][1]*ps;if(xx<0||yy<0||xx>=gs||yy>=gs){gol+=1;say++;continue;}float d=sp[2]-S[(size_t)yy*gs+xx];gol+=d<2.2f/fs+K->ao_r*.05f?1:0;kal+=MAX(0,d);say++;}gol/=say;kal/=say;
   float nl=ne[0]*K->L[0]+ne[1]*K->L[1]+ne[2]*K->L[2],na=n[0]*K->L[0]+n[1]*K->L[1]+n[2]*K->L[2];float dif=MAX(0,.62f*nl+.38f*na);float wrap=MAX(0,(nl+.45f)/1.45f);
   float V3[3]={K->R[0]*-v[0]+K->R[3]*-v[1]+K->R[6]*-v[2],K->R[1]*-v[0]+K->R[4]*-v[1]+K->R[7]*-v[2],K->R[2]*-v[0]+K->R[5]*-v[1]+K->R[8]*-v[2]};float iL=1/sqrtf(V3[0]*V3[0]+V3[1]*V3[1]+V3[2]*V3[2]);for(int e=0;e<3;e++)V3[e]*=iL;
   float H[3]={V3[0]+K->L[0],V3[1]+K->L[1],V3[2]+K->L[2]};iL=1/sqrtf(H[0]*H[0]+H[1]*H[1]+H[2]*H[2]+1e-9f);float nh=MAX(0,(n[0]*.6f+ne[0]*.4f)*H[0]*iL+(n[1]*.6f+ne[1]*.4f)*H[1]*iL+(n[2]*.6f+ne[2]*.4f)*H[2]*iL);float sc=(I->bayrak&4?0:1)*K->spec*(powf(nh,42)*.9f+powf(nh,9)*.12f)*gol*aoo;
   float nv2=MAX(0,ne[0]*V3[0]+ne[1]*V3[1]+ne[2]*V3[2]);float kenar=powf(1-nv2,3);float hem=.5f+.5f*ne[2];float rl=MAX(0,ne[0]*K->Lr[0]+ne[1]*K->Lr[1]+ne[2]*K->Lr[2]);
   const uint8_t*al=A+4*j;float fz=1-expf(-MAX(0,z-K->z0)/K->zl);
   for(int e=0;e<3;e++){float ab=al[e]/255.f;ab*=ab;ab=ab*I->renk[e];ab+=(I->renk[e]*.35f-ab)*I->renk[3];
    float sss=K->sss*expf(-kal/(K->sssr[e]))*wrap*.9f;float li=K->lc[e]*(dif*gol+sss*(1-gol*.55f))+(K->yer[e]+(K->gok[e]-K->yer[e])*hem)*aoo+K->gok[e]*rl*.55f*aoo+K->gok[e]*kenar*.55f*aoo;
    float r=ab*li*(.35f+.65f*aoo)+sc*K->lc[e]*.35f+kenar*.05f*K->gok[e]*aoo;float em=I->isik*(al[3]/255.f)*(I->renk[e]>0?ab*2.2f:0);r+=em;c[e]+=r+(bg[e]-r)*fz;gl[e]+=em*(1-fz);}
   zt+=z;kz++;if(z<zmn)zmn=z;}
  size_t J=(size_t)Y*K->w+X;for(int e=0;e<3;e++){out[4*J+e]=c[e]*ig;if(glow)glow[3*J+e]=gl[e]*ig;}out[4*J+3]=kz?zt/kz:1e9f;}
}
// alan derinliği: derinliğe göre bulanıklık (daire örnekleme)
void dof(const float*in,int w,int h,float odak,float guc,float cmax,float*out){
 float*co=malloc((size_t)w*h*4);
 #pragma omp parallel for
 for(size_t i=0;i<(size_t)w*h;i++){float z=in[4*i+3];co[i]=MIN(cmax,guc*fabsf(z-odak)/MIN(z,odak*6));}
 const int NS=120;float ox[120],oy[120],rr[120];for(int i=0;i<NS;i++){float r=sqrtf((i+.5f)/NS),t=i*2.399963f;ox[i]=r*cosf(t);oy[i]=r*sinf(t);rr[i]=r;}
 #pragma omp parallel for schedule(dynamic,8)
 for(int y=0;y<h;y++)for(int x=0;x<w;x++){size_t j=(size_t)y*w+x;float z=in[4*j+3],cc=co[j];float mx=cc;for(int d=0;d<8;d++){static const int k[8][2]={{1,0},{-1,0},{0,1},{0,-1},{1,1},{-1,1},{1,-1},{-1,-1}};for(int s=1;s<=2;s++){int xx=x+(int)(k[d][0]*cmax*.5f*s),yy=y+(int)(k[d][1]*cmax*.5f*s);if(xx>=0&&yy>=0&&xx<w&&yy<h){float q=co[(size_t)yy*w+xx];if(in[4*((size_t)yy*w+xx)+3]<z&&q>mx)mx=q;}}}
  if(mx<.6f){memcpy(out+3*j,in+4*j,12);continue;}float s0=in[4*j],s1=in[4*j+1],s2=in[4*j+2],ww=1;
  for(int i=0;i<NS;i++){int xx=x+(int)lrintf(ox[i]*mx),yy=y+(int)lrintf(oy[i]*mx);if(xx<0||yy<0||xx>=w||yy>=h)continue;size_t q=(size_t)yy*w+xx;float qc=co[q],zz=in[4*q+3];float d=rr[i]*mx;if(zz>z)qc=MIN(qc,cc);float g=CL(qc-d+1,0,1)/(1+.0f*qc);s0+=in[4*q]*g;s1+=in[4*q+1]*g;s2+=in[4*q+2]*g;ww+=g;}
  out[3*j]=s0/ww;out[3*j+1]=s1/ww;out[3*j+2]=s2/ww;}
 free(co);}
// saydam zar: ağın en öndeki (arka=1: en arkadaki) yüzeyini sahnenin derinliğiyle karşılaştırıp kenar parlaması, leke ve damarla verir ; out: önceden çarpılmış rgba
void zar(const Ornek*in,int ni,const Kam*K,int ss,int arka,const float*renk,float taban,float us,float parlak,float*out){
 int w=K->w*ss,h=K->h*ss;size_t np=(size_t)w*h;static float*Zs=0,*Z2=0;static size_t c2=0;if(np>c2){c2=np;Z2=realloc(Z2,np*4);}
 float*Nk=N;uint8_t*Ak=A;uint16_t*Ok=O;static float*N2=0;static uint8_t*A2=0;static uint16_t*O2=0;static size_t c3=0;if(np>c3){c3=np;N2=realloc(N2,np*12);A2=realloc(A2,np*4);O2=realloc(O2,np*2);}(void)Zs;
 N=N2;A=A2;O=O2;float Mv[12]={K->R[0],K->R[1],K->R[2],K->T[0],K->R[3],K->R[4],K->R[5],K->T[1],K->R[6],K->R[7],K->R[8],K->T[2]};float F=K->f*ss;
 #pragma omp parallel for
 for(size_t i=0;i<np;i++){Z2[i]=1e30f;O2[i]=0;}
 ciz(in,ni,Mv,F,K->cx*ss,K->cy*ss,w,h,0,K->kes,Z2,K->f*1e-4f+1);
 N=Nk;A=Ak;O=Ok;float ig=1.f/(ss*ss);(void)arka;
 #pragma omp parallel for schedule(dynamic,8)
 for(int Y=0;Y<K->h;Y++)for(int X=0;X<K->w;X++){float c[4]={0,0,0,0};for(int sy=0;sy<ss;sy++)for(int sx=0;sx<ss;sx++){int x=X*ss+sx,y=Y*ss+sy;size_t j=(size_t)y*w+x;float z=Z2[j];if(z>1e29f||z>Z[j])continue;
   const Ornek*I=in+O2[j]-1;const float*n=N2+3*j;float v[3]={(x+.5f-K->cx*ss)/F,(y+.5f-K->cy*ss)/F,1};float il=1/sqrtf(v[0]*v[0]+v[1]*v[1]+1);float nv=fabsf(n[0]*v[0]+n[1]*v[1]+n[2])*il;float k=powf(1-CL(nv,0,1),us);
   float L[3];for(int e=0;e<3;e++)L[e]=K->R[3*e]*K->L[0]+K->R[3*e+1]*K->L[1]+K->R[3*e+2]*K->L[2];float H[3]={L[0]-v[0]*il,L[1]-v[1]*il,L[2]-il};float hl=1/sqrtf(H[0]*H[0]+H[1]*H[1]+H[2]*H[2]+1e-9f);float nh=MAX(0,(n[0]*H[0]+n[1]*H[1]+n[2]*H[2])*hl);
   float sp=parlak*(powf(nh,160)*1.6f+powf(nh,40)*.07f);const uint8_t*q=A2+4*j;float d=q[3]/255.f;float al=CL(taban+k*(1-taban)+d*.75f*(.35f+.65f*k),0,1)*I->renk[0];
   for(int e=0;e<3;e++){float ab=q[e]/255.f;ab*=ab;c[e]+=ab*renk[e]*al*(.35f+.9f*k)+sp;}c[3]+=CL(al*.55f+sp,0,1);}
  size_t J=(size_t)Y*K->w+X;for(int e=0;e<4;e++)out[4*J+e]=c[e]*ig;}
}
void geri(int n){while(n-->0&&nc>0){nc--;Cisim*q=C+nc;free(q->x);free(q->c);if(q->tip){free(q->nr);free(q->t);}}}   // son eklenen cisimleri siler
