"""Advect inherited solid-earth fields and renew terrain near the changed margins."""
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from drift import km


GEOMETRY_FIELDS = {"cont", "plate", "boundary", "fragments"}
INHERITED_FIELDS = {"z", "highland", "basin", "belt", "hills"}


def taper(distance, radius):
    t = np.clip(distance/radius, 0, 1)
    return 1 - t*t*(3 - 2*t)


def sample(grid, points):
    h, w = grid.shape
    lon = np.arctan2(points[:, 1], points[:, 0])
    lat = np.arcsin(np.clip(points[:, 2], -1, 1))
    x = ((lon + np.pi) % (2*np.pi))*w/(2*np.pi) - .5
    y = (np.pi/2 - lat)*h/np.pi - .5
    wrapped = np.concatenate([grid[:, -1:], grid, grid[:, :1]], axis=1)
    return map_coordinates(wrapped, [y, x + 1], order=1, mode="nearest")


def reconcile(old, new, history, points):
    if not history["events"]:
        return old
    q = points.reshape(-1, 3)
    sites = history["fine"]
    changed = np.concatenate([np.r_[e.source, e.destination] for e in history["events"]])
    distance = km(cKDTree(sites[changed]).query(q)[0]).reshape(new["z"].shape)
    local = taper(distance, 510)
    changed_mask = old["cont"] != new["cont"]
    local[changed_mask] = 1
    actual = new["cont"]
    edges = history["edges"]
    margin = edges[history["cont"][edges[:, 0]] != history["cont"][edges[:, 1]]]
    centers = sites[margin].sum(axis=1)
    centers /= np.linalg.norm(centers, axis=1)[:, None]
    coast = km(cKDTree(centers).query(q)[0]).reshape(actual.shape)
    result = {}
    for name, inherited in old.items():
        candidate = new[name]
        if name in GEOMETRY_FIELDS:
            result[name] = candidate
        else:
            result[name] = inherited + local*(candidate - inherited)

    # Keep volcanic events in fixed modern plate coordinates. The old catalogue is
    # replayed in unchanged ocean; newly exposed rift floor has no old hot cones.
    local_hot = np.where(~changed_mask & ~actual, old["hot"], 0)
    result["z"] += local*(local_hot - new["hot"])
    result["hot"] = local_hot
    for i, event in enumerate(history["events"], 1):
        destination = new["fragments"] == i
        if not destination.any():
            continue
        origin = event.rotation.inv().apply(q[destination.ravel()])
        interior = 1 - taper(coast[destination], 410)
        for name in INHERITED_FIELDS:
            carried = sample(old[name], origin)
            if name == "z":
                carried += np.maximum(new["suture"][destination],
                                      new["collision_plateau"][destination]) - new["foreland"][destination]
            result[name][destination] += interior*(carried - result[name][destination])

    # Submerged oceanic ground is reset inside the finite-width rifted parcel.
    # On the adjacent margins sea level continues to be set by the shelf model.
    vacated = old["cont"] & ~actual
    depth = 85 + 170*(1 - np.exp(-coast/220))
    result["z"][vacated] = np.minimum(result["z"][vacated], -depth[vacated])
    return result
