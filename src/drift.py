"""Discrete continental-crust transport on the fixed spherical site graph."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

RADIUS_KM = 6371.0


@dataclass
class Event:
    kind: str
    source: np.ndarray
    destination: np.ndarray
    rotation: Rotation
    assignment_error_km: float
    contact_edges: int
    recipient: int
    macro: bool = False

    def describe(self, sites):
        origin = centroid(sites[self.source])
        destination = self.rotation.apply(origin)
        return {
            "kind": self.kind,
            "sites": len(self.source),
            "source_xyz": origin.tolist(),
            "destination_xyz": destination.tolist(),
            "displacement_km": float(km(np.linalg.norm(destination - origin))),
            "rotation_deg": float(np.degrees(self.rotation.magnitude())),
            "max_assignment_error_km": self.assignment_error_km,
            "contact_edges": self.contact_edges,
            **({"macro": True} if self.macro else {}),
        }


def km(chord):
    return 2 * RADIUS_KM * np.arcsin(np.minimum(chord / 2, 1))


def centroid(points):
    mean = points.mean(axis=0)
    return mean / np.linalg.norm(mean)


def components(mask, graph):
    sites = np.flatnonzero(mask)
    _, groups = connected_components(graph[sites][:, sites], directed=False)
    labels = np.full(len(mask), -1, dtype=int)
    labels[sites] = groups
    return labels, np.bincount(groups)


def rotation_between(origin, destination, twist):
    axis = np.cross(origin, destination)
    sine = np.linalg.norm(axis)
    displacement = Rotation.from_rotvec(axis / sine * np.arctan2(sine, origin @ destination))
    return Rotation.from_rotvec(twist * destination) * displacement


def transport(points, ocean_sites, ocean_tree):
    """Prefer nearest vacant sites and count each parcel exactly once."""
    distances, neighbors = ocean_tree.query(points, k=12)
    assignment = np.full(len(points), -1, dtype=int)
    taken = set()
    errors = np.zeros(len(points))
    for index in np.argsort(distances[:, -1])[::-1]:
        for distance, neighbor in zip(distances[index], neighbors[index]):
            if neighbor not in taken:
                taken.add(neighbor)
                assignment[index] = ocean_sites[neighbor]
                errors[index] = km(distance)
                break
    if np.any(assignment < 0) or errors.max() > 245:
        return None
    return assignment, float(errors.max())


def evolve(seed, sites, adjacency, initial, heterogeneity, *, prior=None, kinds=("split", "accretion")):
    rng = np.random.default_rng(np.random.SeedSequence([seed, 190031]))
    left = np.repeat(np.arange(len(sites)), [len(row) for row in adjacency])
    right = np.array([j for row in adjacency for j, _ in row])
    graph = csr_matrix((np.ones(len(left), dtype=bool), (left, right)),
                       shape=(len(sites), len(sites)))
    crust = initial.copy()
    provenance = np.zeros(len(sites), dtype=np.int16)
    events = []
    if prior is not None:
        provenance = prior[0].copy()
        events = list(prior[1])
    tree = cKDTree(sites)

    for kind in kinds:
        source_labels, source_sizes = components(crust, graph)
        coast = crust & (graph @ ~crust)
        candidates = np.flatnonzero(coast & (source_sizes[source_labels] >= 450)
                                    & (provenance == 0))
        for cut in rng.permutation(candidates)[:140]:
            anchor = sites[cut]
            radius = rng.uniform(440, 840) if kind == "split" else rng.uniform(530, 980)
            pool = np.array(tree.query_ball_point(anchor, 2 * np.sin(1.32 * radius / (2 * RADIUS_KM))))
            distance = km(np.linalg.norm(sites[pool] - anchor, axis=1))
            pocket = pool[(distance < radius * (1 + .22 * np.tanh(heterogeneity[pool])))
                          & (source_labels[pool] == source_labels[cut]) & (provenance[pool] == 0)]
            assigned, sizes = components(np.isin(np.arange(len(crust)), pocket), graph)
            source = np.flatnonzero(assigned == assigned[cut])
            if len(source) < 22 or len(source) > .18 * source_sizes[source_labels[cut]]:
                continue

            remaining = crust.copy()
            remaining[source] = False
            labels, retained_sizes = components(remaining, graph)
            old_source = (source_labels == source_labels[cut]) & remaining
            roots = np.unique(labels[old_source])
            if len(roots) != 1:
                continue
            source_root = roots[0]
            center = centroid(sites[source])
            ocean = np.flatnonzero(~remaining)
            ocean_tree = cKDTree(sites[ocean])
            foreign = np.flatnonzero(remaining & (labels != source_root)
                                     & (retained_sizes[labels] >= 180))
            if kind == "accretion" and not len(foreign):
                continue

            # Sea gaps and possible target margins come from the current world graph.
            distance = km(np.linalg.norm(sites[ocean] - center, axis=1))
            low, high = (600, 1650) if kind == "split" else (1250, 4500)
            targets = ocean[(distance >= low) & (distance <= high)]
            if kind == "accretion" and len(targets):
                nearest = km(cKDTree(sites[foreign]).query(sites[targets])[0])
                targets = targets[(nearest > .42 * radius) & (nearest < .95 * radius)]
            for target in rng.permutation(targets)[:35]:
                rot = rotation_between(center, sites[target], rng.uniform(-.72, .72))
                fit = transport(rot.apply(sites[source]), ocean, ocean_tree)
                if fit is None:
                    continue
                destination, error = fit
                # Avoid relabeling essentially stationary material.
                if len(np.intersect1d(source, destination)) > .10 * len(source):
                    continue
                event_nodes = np.isin(np.arange(len(crust)), destination)
                _, pieces = components(event_nodes, graph)
                if len(pieces) != 1:
                    continue
                contacts = graph[destination].nonzero()[1]
                contact_labels = labels[contacts[remaining[contacts]]]
                if kind == "split":
                    if len(contact_labels):
                        continue
                    recipient = -1
                else:
                    recipients = np.unique(contact_labels)
                    if (len(recipients) != 1 or recipients[0] == source_root
                            or retained_sizes[recipients[0]] < 180
                            or not 4 <= len(contact_labels) <= .85 * np.sqrt(len(source)) * 6):
                        continue
                    recipient = int(recipients[0])

                moved = remaining | event_nodes
                assert moved.sum() == crust.sum()
                provenance[destination] = len(events) + 1
                events.append(Event(kind, source, destination, rot, error, len(contact_labels), recipient))
                crust = moved
                break
            else:
                continue
            break

    return crust, provenance, events


_cached_key = None
_cached_result = None


def sample(seed, sites, adjacency, initial, heterogeneity):
    # generate and axes reconstruct identical site geometry from the same seed.
    global _cached_key, _cached_result
    if _cached_key != seed:
        _cached_result = evolve(seed, sites, adjacency, initial, heterogeneity)
        _cached_key = seed
    return _cached_result
