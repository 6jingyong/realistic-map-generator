"""Finite, bounded uplift and foreland response around accreted contacts."""
import numpy as np
from scipy.spatial import cKDTree

import generate as g


def fields(axes, xyz, crust, seed, *, accept_all_recipients=False):
    shape = crust.shape
    empty = np.zeros(shape)
    events = axes["events"]
    if not events:
        return empty, empty.copy(), empty.copy()
    sites, edges = axes["fine"], axes["edges"]
    q = xyz.reshape(-1, 3)
    suture, foreland, plateau = [np.zeros(len(q)) for _ in range(3)]
    rng = np.random.default_rng(np.random.SeedSequence([seed, 200053]))
    provenance = axes["provenance"]
    for i, event in enumerate(events, 1):
        if event.kind != "accretion":
            continue
        a, b = edges.T
        flip = provenance[b] == i
        a, b = np.where(flip, b, a), np.where(flip, a, b)
        recipient = provenance[b] != i if accept_all_recipients else provenance[b] == 0
        keep = (provenance[a] == i) & recipient & axes["cont"][b]
        a, b = a[keep], b[keep]
        p = sites[a] + sites[b]
        p /= np.linalg.norm(p, axis=1)[:, None]
        normal = sites[b] - sites[a]
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        modern = np.sum(
            (np.cross(axes["omega"][axes["fl"][a]], p) -
             np.cross(axes["omega"][axes["fl"][b]], p)) * normal, axis=1)
        # Inherited shortening persists after the motion of modern plates changes.
        shortening = rng.uniform(.09, .16) + .065 * np.maximum(0, np.tanh(modern))
        uplift = 35_000 * (1 / (1 - shortening) - 1) * (3300 - 2800) / 3300
        for output, offset, width, amplitude in [
            (suture, 0, 125, uplift),
            (plateau, -130, 245, uplift * .56),
            (foreland, 270, 112, uplift * .28),
        ]:
            angle = offset / g.R
            center = p * np.cos(angle) + normal * np.sin(angle)
            output[:] = np.maximum(output, g.nearest_field(q, center, amplitude, np.full(len(a), width)))
    # Taper away any response below continental shelf edges.
    indices = cKDTree(sites).query(q)[1]
    land = crust.ravel()
    if not accept_all_recipients:
        foreland *= (provenance[indices] == 0)
    return tuple((v * land).reshape(shape) for v in (suture, plateau, foreland))
