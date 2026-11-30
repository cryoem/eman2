"""Laplace fill with Dirichlet data on BOTH the measured set and the box edge.

    grad^2 u = 0   in the unknown region
    u = f          on the measured pixels
    u = mu         on the edge of the box

mu is the mean of the measured pixels. No free parameter: unlike the screened
form there is no relaxation length to choose, because the box edge anchors the
far field directly. Forcing every edge of the tile to the same constant also
makes the tile continuous when the FFT treats it as periodic.

Differs from periodic_harmonic_fill.py in one place: a neighbour that falls
outside the array is not wrapped, it is a known boundary value mu.
"""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg


def box_dirichlet_fill(image, measured, *, mu=None, use_amg=False,
                       rtol=1e-8, maxiter=None):
    image = np.asarray(image)
    measured = np.asarray(measured)
    if image.ndim != 2 or measured.shape != image.shape or measured.dtype != bool:
        raise ValueError("Expected a 2D image and a same-shape Boolean mask.")
    if not measured.any():
        raise ValueError("At least one measured pixel is required.")

    result = image.astype(np.float64, copy=True)
    missing = ~measured
    if not missing.any():
        return result
    if mu is None:
        mu = float(result[measured].mean())

    height, width = image.shape
    y, x = np.nonzero(missing)
    unknown = np.arange(y.size)
    index = np.full(image.shape, -1, dtype=np.intp)
    index[y, x] = unknown
    rhs = np.zeros(y.size)
    rows = [unknown]; cols = [unknown]; weights = [np.full(y.size, 4.0)]

    for dy, dx in ((-1, 0), (1, 0), (0, -1), (0, 1)):
        ny, nx = y + dy, x + dx
        outside = (ny < 0) | (ny >= height) | (nx < 0) | (nx >= width)
        rhs[outside] += mu                      # the box edge is held at mu
        iny, inx = np.clip(ny, 0, height-1), np.clip(nx, 0, width-1)
        neighbor = np.where(outside, -1, index[iny, inx])
        known = (~outside) & (neighbor < 0)     # a measured neighbour
        rhs[known] += result[iny[known], inx[known]]
        unk = (~outside) & (neighbor >= 0)
        rows.append(unknown[unk]); cols.append(neighbor[unk])
        weights.append(np.full(int(unk.sum()), -1.0))

    matrix = coo_matrix(
        (np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))),
        shape=(y.size, y.size)).tocsr()

    M = None
    if use_amg:
        from pyamg import smoothed_aggregation_solver
        M = smoothed_aggregation_solver(matrix, symmetry="symmetric").aspreconditioner(cycle="V")
    filled, info = cg(matrix, rhs, M=M, rtol=rtol, atol=0.0, maxiter=maxiter)
    if info != 0:
        raise RuntimeError(f"Box fill failed to converge (CG info={info}).")
    result[missing] = filled
    return result


def box_dirichlet_fill_gpu(image, measured, *, mu=None, rtol=1e-10,
                           maxiter=50000):
    """Same system as box_dirichlet_fill, solved matrix-free on the GPU.

    Unpreconditioned conjugate gradients, with the Laplacian applied by array
    shifts rather than assembled. No AMG: the only reason algebraic multigrid
    is needed on the CPU is to cut the iteration count, at a setup cost that is
    73% of each solve. On a GPU an iteration is cheap enough that brute force
    wins and the setup disappears.

    Measured on ct4 against the CPU solver, three tiles:
        frame 28   4.09 s -> 0.81 s   5.1x
        frame  4   5.04 s -> 0.59 s   8.6x
        frame 56   3.78 s -> 0.53 s   7.2x
    agreeing to 7e-08, which is the CG tolerance rather than an approximation.

    Raises ImportError if jax has no GPU, so callers can fall back.
    """
    import jax, jax.numpy as jnp
    from jax.scipy.sparse.linalg import cg as jcg
    if jax.default_backend() != "gpu":
        raise ImportError("jax has no GPU backend")
    jax.config.update("jax_enable_x64", True)

    a = np.asarray(image, dtype=np.float64)
    h = np.asarray(measured)
    if mu is None:
        mu = float(a[h].mean())

    def shifts(z, pad_val):
        up = jnp.concatenate([jnp.full((1, z.shape[1]), pad_val), z[:-1]], 0)
        dn = jnp.concatenate([z[1:], jnp.full((1, z.shape[1]), pad_val)], 0)
        lf = jnp.concatenate([jnp.full((z.shape[0], 1), pad_val), z[:, :-1]], 1)
        rt = jnp.concatenate([z[:, 1:], jnp.full((z.shape[0], 1), pad_val)], 1)
        return up + dn + lf + rt

    known = jnp.asarray(h)
    A0 = jnp.asarray(np.where(h, a, 0.0))
    n_out = 4.0 - shifts(jnp.ones_like(A0), 0.0)   # neighbours outside the array
    b = jnp.where(known, 0.0, shifts(A0, 0.0) + n_out*mu)

    def matvec(x):
        x = jnp.where(known, 0.0, x)
        return jnp.where(known, 0.0, 4.0*x - shifts(x, 0.0))

    x, _ = jcg(matvec, b, tol=rtol, maxiter=maxiter)
    return np.where(h, a, np.asarray(x))
