"""Decode each serializer and compute results without the Fulgor merge/cache."""
import collections
import math
import struct

def decode(path,fmt):
    raw=path.read_bytes(); records={}
    def add(q,cs):
        assert q not in records,('duplicate ordinal',q)
        assert cs==sorted(set(cs)),('unsorted or duplicate colors',q)
        records[q]=cs
    if fmt=='ascii':
        for line in raw.decode().splitlines():
            q,n,*cs=map(int,line.split()); assert n==len(cs);add(q,cs)
    elif fmt=='binary':
        pos=0
        while pos<len(raw):
            q,n=struct.unpack_from('<II',raw,pos);pos+=8
            cs=list(struct.unpack_from('<'+'I'*n,raw,pos));pos+=4*n;add(q,cs)
        assert pos==len(raw)
    else:
        ncolors,=struct.unpack_from('<Q',raw);pos=8
        assert ncolors==64,ncolors
        while pos<len(raw):
            nbits,=struct.unpack_from('<Q',raw,pos);pos+=8
            nbytes=((nbits+63)//64)*8
            bits=int.from_bytes(raw[pos:pos+nbytes],'little');pos+=nbytes;off=0
            def take(n):
                nonlocal off
                assert off+n<=nbits,(off,n,nbits)
                x=(bits>>off)&((1<<n)-1);off+=n;return x
            def delta():
                unary=0
                while take(1)==0:unary+=1
                b=(take(unary)|(1<<unary))-1
                return (take(b)|(1<<b))-1
            def gaps(n):
                vals=[];last=-1
                for _ in range(n):last+=1+delta();vals.append(last)
                return vals
            while off<nbits:
                q=delta();n=delta()
                if n==0:cs=[]
                elif n<int(.25*ncolors):cs=gaps(n)
                elif n<int(.75*ncolors):cs=[i for i in range(ncolors) if take(1)]
                else:
                    absent=set(gaps(ncolors-n));cs=[i for i in range(ncolors) if i not in absent]
                assert len(cs)==n;add(q,cs)
            assert off==nbits
        assert pos==len(raw)
    return records

def oracle(f,threshold,ceil=False):
    k=f['k'];rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1];canon=lambda s:min(s,rc(s))
    d={canon(s[i:i+k]):cs for s,cs in zip(f['unitigs'],f['colors']) for i in range(len(s)-k+1)}
    result={}
    for i,s in enumerate(f['queries']):
        cs=[d.get(canon(s[j:j+k]),[]) for j in range(len(s)-k+1)];pos=sum(bool(c) for c in cs)
        scores=collections.Counter(x for c in cs for x in c)
        if threshold is None:limit=pos
        else:limit=math.ceil(pos*threshold) if ceil else int(pos*threshold)
        result[i]=[x for x in range(f['num_colors']) if scores[x]>=limit] if pos else []
    return result
