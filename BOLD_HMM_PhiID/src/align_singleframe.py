import numpy as np

def original_clock(clock,scan_index,decoded):
    take=clock[:,0]==scan_index
    time=clock[take,1]
    valid=decoded["valid"]
    np.testing.assert_array_equal(time+1,decoded["tr"][valid])
    np.testing.assert_array_equal(time,np.flatnonzero(valid))
    return take,time
