# independent numpy implementation: count witnesses in window (lo, hi] for the 4 families
import sys, numpy as np
lo, hi = int(sys.argv[1]), int(sys.argv[2])
def shifts():
    A1=[2**j+1 for j in range(1,45)]; A2=[2**j-1 for j in range(1,45)]
    A3=[];A4=[];f=1
    for j in range(1,22):
        f*=j; A3.append(f+1)
        if j>1: A4.append(f-1)
    return {'2^j+1':A1,'2^j-1':A2,'j!+1':A3,'j!-1':A4}
lim=int((hi+10**12)**0.5)+2  # generous
lim=int((hi*2)**0.5)+3
s=np.ones(lim+1,bool); s[:2]=False
for i in range(2,int(lim**0.5)+1):
    if s[i]: s[i*i::i]=False
primes=np.nonzero(s)[0].astype(np.int64)
N=hi-lo
ns=np.arange(lo+1,hi+1,dtype=np.int64)
for name,A in shifts().items():
    alive=np.ones(N,bool)
    for a in A:
        if a>=hi: continue
        # n+a squarefree needed for n>a
        lo_n=max(lo+1,a+1)
        if lo_n>hi: continue
        off=lo_n-(lo+1); m=hi-lo_n+1
        base=lo_n+a
        sq=np.ones(m,bool)
        for p in primes:
            P=int(p)*int(p)
            if P>base+m: break
            r=(-base)%P
            sq[r::P]=False
        alive[off:off+m]&=sq
    w=ns[alive]
    gap=int(np.diff(w).max()) if len(w)>1 else 0
    print(name,len(w),int(w[-1]) if len(w) else 0,gap,int(w.sum()))
