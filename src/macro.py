"""Split an ancestral continent along a coherent belt and rotate a major daughter."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import min_weight_full_bipartite_matching
from scipy.spatial import cKDTree

from drift import Event, RADIUS_KM, centroid, components, evolve, km, rotation_between


def adjacency_graph(adjacency):
    starts = np.repeat(np.arange(len(adjacency)), [len(row) for row in adjacency])
    ends = np.array([j for row in adjacency for j, _ in row])
    return csr_matrix((np.ones(len(starts), dtype=bool), (starts, ends)),
                      shape=(len(adjacency), len(adjacency)))


def remap(parcels, tree, vacant, max_error=200):
    distance, neighbors = tree.query(parcels, k=16)
    feasible = km(distance) <= max_error
    if not feasible.any(axis=1).all():
        return None
    row = np.repeat(np.arange(len(parcels)), 16)[feasible.ravel()]
    columns = neighbors[feasible]
    # No zero-cost edge is omitted by the sparse solver.
    cost = distance[feasible]**2 + 1e-8
    edges = csr_matrix((cost, (row, columns)), shape=(len(parcels), len(vacant)))
    try:
        i, j = min_weight_full_bipartite_matching(edges)
    except ValueError:
        return None
    error = km(np.linalg.norm(parcels[i] - tree.data[j], axis=1)).max()
    result = np.empty(len(parcels), dtype=int)
    result[i] = vacant[j]
    return result, float(error)


def split(seed, sites, adjacency, plate, initial, heterogeneity, *, coherent=False, oblique=False):
    graph = adjacency_graph(adjacency)
    labels, sizes = components(initial, graph)
    members = np.flatnonzero(labels == sizes.argmax())
    if len(members) < 850:
        return None
    rng = np.random.default_rng(np.random.SeedSequence([seed, 220147]))
    attempts = []
    for _ in range(180 if coherent else 90):
        normal = rng.normal(size=3)
        normal /= np.linalg.norm(normal)
        balance = rng.uniform(.16, .31)
        # A correlated weak-zone displacement preserves coherent, irregular conjugate margins.
        projection = sites[members] @ normal + .012*np.tanh(heterogeneity[members])
        size = int(np.clip(round(balance*len(members)), 240, len(members) - 420))
        source = np.sort(members[np.argpartition(projection, -size)[-size:]])
        selected = np.zeros(len(sites), dtype=bool)
        selected[source] = True
        a, b = graph[source].nonzero()
        contact = ~selected[b] & (labels[b] == sizes.argmax())
        if not 15 <= contact.sum() <= min(190, 6*np.sqrt(size)):
            continue
        a, b = source[a[contact]], b[contact]
        contact_xyz = sites[a] + sites[b]
        center = centroid(sites[source])
        tangent = normal - center*(center @ normal)
        tangent /= np.linalg.norm(tangent)
        if oblique:
            # Measure transverse scatter in the actual spherical cutting plane.
            if np.ptp(.5 * (contact_xyz @ normal)) > .06:
                continue
        elif np.ptp(contact_xyz @ tangent) > .23:
            continue
        plate_alignment = np.mean(plate[a] != plate[b])
        score = size * (1 + .8*plate_alignment) / (1 + contact.sum()/170)
        attempts.append((score, source, selected, center, tangent))

    for _, source, selected, center, tangent in sorted(attempts, key=lambda x: -x[0])[:(100 if coherent else 52)]:
        group, _ = components(selected, graph)
        if coherent:
            # Keep the two largest coherent sides of the proposed belt. Assign
            # pockets cut off by the belt to the adjoining daughter.
            source_sizes = np.bincount(group[source])
            source = source[group[source] == source_sizes.argmax()]
            selected = np.zeros(len(sites), dtype=bool)
            selected[source] = True
            retained = members[~selected[members]]
            labels_left, _ = components(initial & ~selected, graph)
            retained_sizes = np.bincount(labels_left[retained])
            remainder = retained[labels_left[retained] == retained_sizes.argmax()]
            source = np.setdiff1d(members, remainder, assume_unique=True)
            if not 240 <= len(source) <= .36*len(members):
                continue
            selected[source] = True
            center = centroid(sites[source])
            tangent -= center*(center @ tangent)
            tangent /= np.linalg.norm(tangent)
        else:
            if np.any(group[source] != group[source[0]]):
                continue
            labels_left, _ = components(initial & ~selected, graph)
            retained = members[~selected[members]]
            if np.any(labels_left[retained] != labels_left[retained[0]]):
                continue
        prepared = initial & ~selected
        vacant = np.flatnonzero(~prepared & ~(graph @ prepared))
        tree = cKDTree(sites[vacant])
        side = np.cross(center, tangent)
        for distance in (650, 950, 1300, 1750, 2250):
            turn = distance / RADIUS_KM
            for skew, twist in ((0., 0.), (.28, .115), (-.28, -.115), (.53, -.18), (-.53, .18)):
                movement = tangent*np.cos(skew) + side*np.sin(skew)
                target = center*np.cos(turn) + movement*np.sin(turn)
                rotation = rotation_between(center, target, twist)
                fit = remap(rotation.apply(sites[source]), tree, vacant)
                if fit is None:
                    continue
                relocated, error = fit
                moved = np.zeros(len(sites), dtype=bool)
                moved[relocated] = True
                group, _ = components(moved, graph)
                if np.any(group[relocated] != group[relocated[0]]):
                    continue
                assert (moved | prepared).sum() == initial.sum()
                tracer = moved.astype("i2")
                event = Event("split", source, relocated, rotation, error, 0, -1, macro=True)
                return moved | prepared, tracer, [event]
    return None


_cache = None
_key = None


def sample(seed, sites, adjacency, plate, initial, heterogeneity, *, coherent=False, fallback=False):
    global _cache, _key
    if _key != (seed, coherent, fallback):
        scenario = split(seed, sites, adjacency, plate, initial, heterogeneity, coherent=coherent)
        if scenario is None and fallback:
            scenario = split(seed, sites, adjacency, plate, initial, heterogeneity,
                             coherent=coherent, oblique=True)
        if scenario is None:
            _cache = initial.copy(), np.zeros(len(sites), dtype="i2"), []
        else:
            crust, tracer, events = scenario
            _cache = evolve(seed, sites, adjacency, crust, heterogeneity,
                            prior=(tracer, events), kinds=("accretion",))
        _key = seed, coherent, fallback
    return _cache
