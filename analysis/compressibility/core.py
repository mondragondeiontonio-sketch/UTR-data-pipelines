"""Frozen 6-mer Huffman kernels, preserving the source pilot function ASTs."""
import heapq
import numpy as np
ALPHABET = 4096

def huffman_lengths(counts,smoothing=1):
    counts=np.asarray(counts,dtype=np.int64)
    if counts.shape!=(4096,) or (counts<0).any() or smoothing<=0:raise ValueError('Complete 4096 alphabet and positive smoothing required')
    # Tie: weight, then numeric minimum leaf id, then monotonically assigned node.
    heap=[(int(w)+int(smoothing),i,i) for i,w in enumerate(counts)];heapq.heapify(heap)
    children={};serial=4096
    while len(heap)>1:
        a=heapq.heappop(heap);b=heapq.heappop(heap);children[serial]=(a[2],b[2]);heapq.heappush(heap,(a[0]+b[0],min(a[1],b[1]),serial));serial+=1
    lengths=np.zeros(4096,np.int16);stack=[(heap[0][2],0)]
    while stack:
        n,depth=stack.pop()
        if n<4096:lengths[n]=depth
        else:stack.extend((c,depth+1) for c in children[n])
    return lengths

def sequence_metrics(tokens,lengths):
    n=len(tokens)
    if n==0:return None,None
    bits=int(np.asarray(lengths)[tokens].sum());return bits/(6*n),bits/(12*n)

def tokenize(codes,lengths):
    n=codes.shape[1]//6
    if n==0:return np.empty((len(codes),0),np.uint16),lengths//6
    x=codes[:,:n*6].reshape(len(codes),n,6).astype(np.int32)-1
    valid=np.arange(n)[None,:]<(lengths//6)[:,None]
    x=np.maximum(x,0)
    tok=(x*np.array([1024,256,64,16,4,1])).sum(2).astype(np.uint16)
    return tok,lengths//6

def unique_train(data,k):
    # Sorting the byte representation makes the identity independent of row order.
    rows=np.flatnonzero(data['outer']!=k)
    _,first=np.unique(data['codes'][rows],axis=0,return_index=True)
    return rows[first]

def fit_counts(tokens,ntokens,train,budget,seed):
    rng=np.random.default_rng(seed);order=rng.permutation(train);counts=np.zeros(4096,np.int64);used=0;seen=0
    for i in order:
        n=int(ntokens[i]);take=min(n,budget-used)
        if take<=0:
            if used>=budget:break
            continue
        if take<n:vals=tokens[i,rng.choice(n,take,replace=False)]
        else:vals=tokens[i,:n]
        counts+=np.bincount(vals,minlength=4096);used+=take;seen+=1
        if used==budget:break
    if used!=budget:raise ValueError('INSUFFICIENT_UNIQUE_TOKENS; never upsample')
    return counts,seen
