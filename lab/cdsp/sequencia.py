#!/usr/bin/env python3
"""Splits recordings into exports and compares them. Reads files only."""
import glob,struct,sys
from analisar import load,where,BASE,STEP
from collections import Counter
def exports():
    out=[]
    for p in sorted(glob.glob('gravacoes/*.txt')):
        r=load(p);w=[i for i,x in enumerate(r) if x[1]=='->' and x[2]==0x13 and x[4] and x[4][2]==0x40]
        g=[[w[0]]]
        for a,b in zip(w,w[1:]):
            if any(x[1]=='->' and x[2]==0x3F for x in r[a:b]): g.append([])
            g[-1].append(b)
        for q in g: out.append((p,r,q[0],q[-1]))
    return out
def mem(r,a,b):
    m={}
    for t,d,c,n,x in r[a:b]:
        if d=='->' and c==0x13 and x:
            k=x[3]<<8|x[4]
            for i in range((n-5)//4): m[k+i]=(x[5+4*i:9+4*i],x[2])
    return m
if __name__=='__main__':
    E=exports();print(len(E),'exports')
    p,r,a,b=E[0]
    print('--- around the data of export 1');last=None;t0=r[a][0]
    lo=max(0,a-60);hi=min(len(r),b+90)
    for i in range(lo,hi):
        t,d,c,n,x=r[i];
        if c==0x13 and d=='->' and x and x[2]==0x40:
            k=where(x[3]<<8|x[4])
            if k!=last: print(f'{t-t0:7.3f} [{k} data, flag 40 ...]')
            last=k;continue
        if d=='<-' and n==1: continue
        last=None;print(f'{t-t0:7.3f} {d} {c:02X} {n:3d}',x.hex()[:60] if x else '')
