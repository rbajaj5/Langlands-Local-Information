"""Check the Haar frame replacement in Haar-Comparison.md §4 with NumPy.

Use the diagonal line densities at z=1/n, not a simulated determinant law.
The first d columns of a Haar unitary suffice. Work in the span of the
original d-frame and its rotation, leaving R-2d unit singular values.
"""
import os
from itertools import product

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def adjoint(x):
    return x.conj().T


def check_frame(n, seed):
    words = np.array(list(product(range(5), repeat=n)))
    weights = np.where(words == 0, 1 + 4 / n, 1 - 1 / n)
    roots = np.tile(np.sqrt(weights.prod(axis=1)), 2 * n)
    # A shift permutes the second list, which is immaterial under Haar rotation.
    d = len(roots)
    R = (5**n - 1)**2 // 4
    require(2 * d <= R, "disjoint exceptional frames must fit")
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((R, d)) + 1j * rng.standard_normal((R, d))
    q, r = np.linalg.qr(z, mode="reduced")
    q *= np.diag(r) / np.abs(np.diag(r))
    del z, r
    top = q[:d]
    bottom_gram = adjoint(q[d:]) @ q[d:]
    eye = np.eye(d)
    require(np.max(np.abs(bottom_gram + adjoint(top) @ top - eye)) < 1e-11,
            "Haar columns are orthonormal")
    eig, vectors = np.linalg.eigh(bottom_gram)
    require(eig.min() > 0, "polar frame exists")
    pos = (vectors * np.sqrt(eig)) @ adjoint(vectors)
    # In the basis [J, polar((I-JJ*)Q)] the original frame has blocks
    # [top, pos] vertically and the orthogonalized frame has blocks [0,I].
    frame = np.vstack((top, pos))
    orth = np.vstack((np.zeros_like(top), eye))
    eta = np.sqrt(max(0, 1 - eig.min()))
    distance = np.sqrt(2 * (1 - np.sqrt(eig.min())))
    require(distance <= np.sqrt(2) * eta + 1e-12, "polar displacement")

    def rotate(u):
        result = (u * (roots - 1)) @ adjoint(u)
        result[np.diag_indices(2*d)] += 1
        result[:d] *= roots[:, None]
        return result

    rotated = rotate(frame)
    replaced = rotate(orth)
    predicted = np.tile(roots, 2)
    require(np.max(np.abs(replaced - np.diag(predicted))) < 1e-11,
            "orthogonalized union of the two lists")
    singular = np.linalg.svd(rotated, compute_uv=False)
    error = np.max(np.abs(singular - np.sort(predicted)[::-1]))
    bound = 2 * max(1, roots.max()) * np.max(np.abs(roots - 1)) * distance
    require(error <= bound + 1e-10, "ordered singular-value perturbation")
    print(f"seed={seed} n={n} R={R} d={d} unchanged={R-2*d}")
    print(f"overlap={eta:.8f} frame_distance={distance:.8f}")
    print(f"max_list_error={error:.8f} perturbation_bound={bound:.8f}")
    print("PASS")


if __name__ == "__main__":
    check_frame(n=3, seed=338)
