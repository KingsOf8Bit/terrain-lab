"""Label cells with explicit equivalences across both periodic cuts."""
import numpy as np
from scipy import ndimage


def wrapped_labels(mask, diagonal=True):
    labels, count = ndimage.label(mask, ndimage.generate_binary_structure(2, 2 if diagonal else 1))
    parent = np.arange(count + 1)

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for arr in (labels, labels.T):
        for shift in ((-1, 0, 1) if diagonal else (0,)):
            a, b = arr[0], np.roll(arr[-1], shift)
            for i, j in zip(a, b):
                if i and j:
                    parent[root(i)] = root(j)
    while not np.array_equal(parent, parent[parent]):
        parent = parent[parent]
    return np.unique(parent, return_inverse=True)[1][labels]
