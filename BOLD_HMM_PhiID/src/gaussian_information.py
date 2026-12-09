import numpy as np

def principal_entropies(cov):
    """Half log determinants. Dimension-dependent entropy constants cancel in MI."""
    entropy={0:np.zeros(len(cov))}
    for mask in range(1,16):
        indices=[i for i in range(4) if mask>>i&1]
        sign,ld=np.linalg.slogdet(cov[:,indices][:,:,indices])
        entropy[mask]=np.where(sign>0,ld*.5,np.nan)
    return entropy
