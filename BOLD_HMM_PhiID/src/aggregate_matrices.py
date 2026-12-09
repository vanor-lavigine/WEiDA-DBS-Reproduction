from common import I,J,NAMES,SWAP,np

def pair_matrices(values):
    matrices=np.full((len(NAMES),78,78),np.nan)
    matrices[:,I,J]=values.T
    matrices[:,J,I]=values[:,SWAP].T
    np.testing.assert_allclose(matrices,matrices[SWAP].transpose(0,2,1),equal_nan=True)
    return matrices
