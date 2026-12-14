import numpy as np
def g6(path):
    s=open(path).read().strip().encode()
    if s[0]==126: n=((s[1]-63)<<12)|((s[2]-63)<<6)|(s[3]-63); body=s[4:]
    else: n=s[0]-63; body=s[1:]
    bits=[]
    for c in body:
        v=c-63; bits+= [(v>>(5-k))&1 for k in range(6)]
    A=np.zeros((n,n),int); k=0
    for j in range(1,n):
        for i in range(j):
            A[i,j]=A[j,i]=bits[k]; k+=1
    return A
