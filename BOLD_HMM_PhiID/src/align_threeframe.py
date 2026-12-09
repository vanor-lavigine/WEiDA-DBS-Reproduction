import numpy as np

def check_window_blocks(raw,scan_rows,center,single_frame_raw):
    for block,lag in enumerate([-1,0,1]):
        np.testing.assert_array_equal(raw[scan_rows,block*78:(block+1)*78],single_frame_raw[center+lag])
