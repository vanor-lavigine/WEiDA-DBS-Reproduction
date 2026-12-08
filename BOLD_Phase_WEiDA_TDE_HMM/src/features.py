import numpy as np


def segments(mask):
    edges = np.diff(np.r_[False, mask, False].astype(int))
    return zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1))


def orient(vectors, valid, ref):
    """Anchor each contiguous run to a fixed ROI at its strongest loading,
    then propagate each eigenvector sign independently in both directions."""
    aligned = vectors.copy()
    for lo, hi in segments(valid):
        for axis in range(2):
            v = aligned[lo:hi, :, axis]
            anchor = np.argmax(abs(v[:, ref]))
            if v[anchor, ref] < 0:
                v[anchor] *= -1
            for indices, step in [(range(anchor+1, len(v)), -1), (range(anchor-1, -1, -1), 1)]:
                for i in indices:
                    if v[i] @ v[i+step] < 0:
                        v[i] *= -1
    return aligned


def embed(features, radius):
    xs, lengths, mapping = [], [], []
    for scan, frames in enumerate(features):
        for lo, hi in segments(np.isfinite(frames).all(1)):
            mid = np.arange(lo+radius, hi-radius)
            if not len(mid):
                continue
            xs.append(frames[mid[:, None] + np.arange(-radius, radius+1)].reshape(len(mid), -1))
            lengths.append(len(mid))
            mapping.extend((scan, int(t)) for t in mid)
    return np.concatenate(xs), np.array(lengths), np.array(mapping)
