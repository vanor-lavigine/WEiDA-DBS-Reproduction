import numpy as np

def scope_index(z,scope):
    if scope=="global":
        keep=z>0
    elif scope.startswith("state"):
        keep=z==int(scope[-1])
    else:
        a,b=map(int,scope.split("_")[1:])
        return np.flatnonzero((z[:-1]==a)&(z[1:]==b))+1
    return np.flatnonzero(keep[:-1]&keep[1:])+1
