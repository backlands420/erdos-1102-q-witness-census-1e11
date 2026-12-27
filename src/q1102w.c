// Erdos 1102: Q-witness census. n is a witness for A if n+a is squarefree for every a in A with a<n.
// usage: q1102 N   (counts up to N, N<=~1.5e10)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef unsigned long long u64; typedef __uint128_t u128;
#define NF 4
#define SEG (1u<<22)
static int nsh[NF]; static u64 sh[NF][64];
static uint32_t *pr; static int npr; static u64 *p2;
typedef struct { u64 cnt, sum, first, last, maxgap, gapat; } SegRes;
typedef struct { u64 cnt[NF][12]; } dummy;
int main(int argc,char**argv){
  u64 N=strtoull(argv[1],0,10); u64 S0=argc>2?strtoull(argv[2],0,10):0;
  // shifts
  for(int j=1;j<=40;j++){ u64 v=1ULL<<j; if(v-1<=N) sh[1][nsh[1]++]=v-1; if(v+1<=N) sh[0][nsh[0]++]=v+1; }
  { u64 f=1; for(int j=1;j<=20;j++){ f*=j; if(f+1>N) break; sh[2][nsh[2]++]=f+1; if(j>1) sh[3][nsh[3]++]=f-1; } }
  // fix: A3 includes j=1 -> 2; A4 j>1
  u64 maxsh=0; for(int f=0;f<NF;f++) for(int i=0;i<nsh[f];i++) if(sh[f][i]>maxsh) maxsh=sh[f][i];
  u64 lim=(u64)sqrt((double)(N+maxsh))+2;
  char *isc=calloc(lim+1,1); pr=malloc(sizeof(uint32_t)*(lim/2+10));
  for(u64 i=2;i<=lim;i++){ if(!isc[i]){ pr[npr++]=i; for(u64 j=i*i;j<=lim;j+=i) isc[j]=1; } }
  p2=malloc(8*npr); for(int i=0;i<npr;i++) p2[i]=(u64)pr[i]*pr[i];
  u64 nseg=(N-S0+SEG-1)/SEG; // n in [1,N]: segment s covers n in [s*SEG+1, (s+1)*SEG]
  SegRes (*res)[NF]=calloc(nseg,sizeof(*res));
  u64 (*chk)[NF]=NULL; // checkpoint counts per segment computed later via block counts below
  // per segment per family keep count and sum; checkpoints at powers of 10 handled by segment-aligned? use exact: store witnesses boundaries via per-segment arrays of counts<=checkpoint
  int ncp=11; u64 cp[12]; cp[0]=1; for(int i=1;i<ncp;i++) cp[i]=cp[i-1]*10;
  u64 *cpc=calloc(nseg*NF*ncp,8), *cps=calloc(nseg*NF*ncp,8);
  #pragma omp parallel
  {
    unsigned char *al=malloc(SEG);
    #pragma omp for schedule(dynamic,1)
    for(long long s=0;s<(long long)nseg;s++){
      u64 L=S0+(u64)s*SEG+1; // n=L+idx
      u64 len=SEG; if(L+len-1>N) len=N-L+1;
      for(int f=0;f<NF;f++){
        memset(al,1,len);
        for(int k=0;k<nsh[f];k++){
          u64 a=sh[f][k]; if(a>=L+len-1) continue; // need n>a
          u64 st=0; if(a>=L) st=a-L+1; // first idx with n>a
          for(int q=0;q<npr;q++){
            u64 P=p2[q]; if(P>L+len-1+a) break;
            // n+a ≡ 0 mod P  -> n ≡ -a mod P
            u64 r=(P-(a%P))%P; // n mod P
            u64 nm=L%P; u64 idx=(r+P-nm)%P;
            while(idx<st) idx+=P;
            for(;idx<len;idx+=P) al[idx]=0;
          }
        }
        SegRes*R=&res[s][f]; R->first=0;R->last=0;R->maxgap=0;R->gapat=0;R->cnt=0;R->sum=0;
        u64 prev=0;
        for(u64 i=0;i<len;i++) if(al[i]){ u64 n=L+i; R->cnt++; R->sum+=n; if(!R->first) R->first=n; else if(n-prev>R->maxgap){R->maxgap=n-prev;R->gapat=prev;} prev=n;
          for(int c=0;c<ncp;c++) if(n<=cp[c]){ cpc[(s*NF+f)*ncp+c]++; cps[(s*NF+f)*ncp+c]+=n; } }
        R->last=prev;
      }
    }
  }
  const char*nm[NF]={"2^j+1","2^j-1","j!+1","j!-1"};
  for(int f=0;f<NF;f++){
    u64 tot=0,sum=0,prev=0,mg=0,mgat=0,last=0;
    for(u64 s=0;s<nseg;s++){ SegRes*R=&res[s][f]; if(!R->cnt) continue;
      if(prev && R->first-prev>mg){mg=R->first-prev;mgat=prev;}
      if(R->maxgap>mg){mg=R->maxgap;mgat=R->gapat;}
      tot+=R->cnt; sum+=R->sum; prev=R->last; }
    printf("family %s: total<=%llu = %llu, last=%llu, maxgap=%llu (%llu->%llu), sum mod 2^64=%llu\n",nm[f],N,tot,prev,mg,mgat,mgat+mg,sum);
    printf("  checkpoints:");
    for(int c=1;c<ncp && cp[c]<=N;c++){ u64 t=0,ss=0; for(u64 s=0;s<nseg;s++){ t+=cpc[(s*NF+f)*ncp+c]; ss+=cps[(s*NF+f)*ncp+c]; } printf(" 1e%d:%llu(sum %llu)",c,t,ss); }
    printf("\n");
  }
  return 0;
}
