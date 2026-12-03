"""Map-scale geometric diagnostics in kilometres, with spherical area weights."""
import numpy as np
from scipy.ndimage import label
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import audit
from drift import km
import shelf

R = shelf.R


def chord(distance):
    return 2 * np.sin(distance / (2 * R))


def neighbors(shape):
    h, w = shape
    i = np.arange(h * w).reshape(shape)
    return np.stack((np.roll(i, -1, 1), np.roll(i, 1, 1),
                     np.vstack((i[1:], i[-1:])), np.vstack((i[:1], i[:-1]))), axis=-1).reshape(-1, 4)


def coordinates(p):
    return [float(np.degrees(np.arctan2(p[1], p[0]))), float(np.degrees(np.arcsin(p[2])))]


def unit(v):
    return v / np.linalg.norm(v)


def thin(indices, q, separation):
    kept = []
    limit = np.cos(separation / R)
    for i in indices:
        if not kept or np.max(q[kept] @ q[i]) < limit:
            kept.append(i)
    return kept


def peninsulas(z, q, area, land, sea, topology, labels, areas):
    """Close a cap around a coastal tip and measure its actual land attachment."""
    coast = land & sea[topology].any(axis=1)
    ids = np.flatnonzero(coast & (areas[labels] >= 1e6))
    centers = thin(ids, q, 285)
    radius_tree = cKDTree(q[land])
    land_indices = np.flatnonzero(land)
    h, w = z.shape
    ew = 2 * np.pi * R / w
    lat = np.arcsin(q[:, 2])
    edge_lengths = np.column_stack([
        np.full(len(q), np.pi * R / h), np.full(len(q), np.pi * R / h),
        ew * np.cos(lat - np.pi / (2 * h)), ew * np.cos(lat + np.pi / (2 * h)),
    ])
    flags = np.zeros(len(q), dtype=bool)
    index = np.full(len(q), -1, dtype=int)
    candidates = []
    for center in centers:
        parent = labels[center]
        for radius in (360, 650, 1000, 1450, 2000):
            cells = land_indices[radius_tree.query_ball_point(q[center], chord(radius))]
            cells = cells[labels[cells] == parent]
            size = area[cells].sum()
            if not 70_000 <= size <= min(4e6, .30 * areas[parent]):
                continue
            flags[cells] = True
            adj = topology[cells]
            cut = (~flags[adj]) & (labels[adj] == parent)
            flags[cells] = False
            marine = sea[adj]
            roots = cells[cut.any(axis=1)]
            gate = edge_lengths[cells][cut].sum()
            seaside = edge_lengths[cells][marine].sum()
            if len(roots) < 2 or gate < 70 or seaside / (seaside + gate) < .60:
                continue
            # Reject bounds that include disconnected scraps of the same parent.
            index[cells] = np.arange(len(cells))
            endpoints = index[adj].ravel()
            index[cells] = -1
            edges = endpoints >= 0
            starts = np.repeat(np.arange(len(cells)), 4)[edges]
            graph = csr_matrix((np.ones(edges.sum()), (starts, endpoints[edges])),
                               shape=(len(cells), len(cells)))
            if connected_components(graph, directed=False, return_labels=False) != 1:
                continue
            gate_center = unit(q[roots].mean(axis=0))
            penetration = float(km(np.linalg.norm(q[center] - gate_center)))
            body_width = 2 * np.sqrt(size / np.pi)
            ratio = gate / body_width
            if penetration < 275 or gate > 1.40 * penetration or not .12 <= ratio <= 1.25:
                continue
            score = penetration * (seaside / (seaside + gate)) / (1 + .5 * ratio)
            candidates.append((score, cells, {
                "tip": coordinates(q[center]), "root": coordinates(gate_center),
                "area_km2": float(size), "root_km": float(gate),
                "protrusion_km": penetration, "root_to_equivalent_width": float(ratio),
                "kind": "narrow" if ratio < .55 else "broad",
            }))
    results = []
    for _, cells, row in sorted(candidates, reverse=True, key=lambda x: x[0]):
        if any(area[np.intersect1d(cells, other)].sum() > .43 * min(row["area_km2"], old["area_km2"])
               for other, old in results):
            continue
        results.append((cells, row))
    return [row for _, row in results]


def oriented_sample(values, center, angle, along, across):
    east = unit(np.cross([0, 0, 1], center))
    north = np.cross(center, east)
    x = east * np.cos(angle) + north * np.sin(angle)
    y = np.cross(center, x)
    p = center + np.asarray(along)[..., None] * x / R + np.asarray(across)[..., None] * y / R
    p /= np.linalg.norm(p, axis=-1, keepdims=True)
    h, w = values.shape
    lon = np.arctan2(p[..., 1], p[..., 0])
    lat = np.arcsin(p[..., 2])
    col = ((lon + np.pi) % (2 * np.pi)) * w / (2 * np.pi) - .5
    row = (np.pi / 2 - lat) * h / np.pi - .5
    return values[np.clip(np.floor(row + .5).astype(int), 0, h - 1),
                  np.floor(col + .5).astype(int) % w]


def channel_section(wet, step, cell):
    """Verify two open ends and a locally disconnecting bank-to-bank throat."""
    middle = wet.shape[0] // 2
    center = wet.shape[1] // 2
    if not wet[middle, center]:
        return None
    banks = np.flatnonzero(~wet[middle])
    left, right = banks[banks < center], banks[banks > center]
    if not len(left) or not len(right):
        return None
    lo, hi = left[-1], right[0]
    width = (hi - lo - 1) * step
    if not 2 * cell <= width <= 350:
        return None
    groups, _ = label(wet)
    region = groups == groups[middle, center]
    if min(region[0].sum(), region[-1].sum()) * step <= max(1.5 * width, 420):
        return None
    if min(region[0, :center].sum(), region[0, center:].sum(),
           region[-1, :center].sum(), region[-1, center:].sum()) * step < .4 * width:
        return None
    blocked = wet.copy()
    blocked[middle, lo:hi + 1] = False
    after, _ = label(blocked)
    if set(after[0, region[0]]) & set(after[-1, region[-1]]):
        return None
    return float(width)


def straits(z, q, land, sea, topology):
    coast_indices = np.flatnonzero(land & sea[topology].any(axis=1))
    sea_indices = np.flatnonzero(sea)
    if not len(coast_indices) or not len(sea_indices):
        return []
    clearance = km(cKDTree(q[coast_indices]).query(q[sea_indices], workers=2)[0])
    cell = np.pi * R / z.shape[0]
    centers = thin(sea_indices[(clearance > .75 * cell) & (clearance < 230)], q, 235)
    along, across = np.meshgrid(np.arange(-500, 501, 25), np.arange(-550, 551, 25), indexing="ij")
    sea_grid = sea.reshape(z.shape)
    result = []
    for i in centers:
        widths = []
        for angle in np.arange(8) * np.pi / 8:
            wet = oriented_sample(sea_grid, q[i], angle, along, across)
            width = channel_section(wet, 25, cell)
            if width is not None:
                widths.append((width, float(np.degrees(angle))))
        if widths:
            width, angle = min(widths)
            if not result or np.max(q[[r[0] for r in result]] @ q[i]) < np.cos(425 / R):
                result.append((i, {"center": coordinates(q[i]), "width_km": width, "bearing_from_east": angle}))
    return [case for _, case in result]


def shape_components(mask, q, area, minimum, field):
    labs = shelf.components(mask)
    areas = shelf.areas(labs, area)
    areas[0] = 0
    cases = []
    for i in np.flatnonzero(areas >= minimum):
        cells = labs.ravel() == i
        center = unit(np.average(q[cells], axis=0, weights=area.ravel()[cells]))
        east = unit(np.cross([0, 0, 1], center))
        north = np.cross(center, east)
        xy = np.column_stack((q[cells] @ east, q[cells] @ north)) * R
        if len(xy) < 3:
            continue
        cov = np.cov(xy, rowvar=False, aweights=area.ravel()[cells])
        eig = np.linalg.eigvalsh(cov)
        case = {"center": coordinates(center), "area_km2": float(areas[i]),
                "elongation": float(np.sqrt(eig[1] / max(eig[0], 1))),
                "signal_m": float(np.max(field.ravel()[cells]))}
        cases.append(case)
    return sorted(cases, key=lambda x: x["area_km2"], reverse=True)


def features(data, tracks, with_coasts=True):
    z = data["z"]
    xyz, area = shelf.grid(z.shape)
    q = xyz.reshape(-1, 3)
    topology = neighbors(z.shape)
    land = z.ravel() > 0
    labels = shelf.components(z > 0).ravel()
    land_areas = shelf.areas(labels.reshape(z.shape), area)
    land_areas[0] = 0
    wet = shelf.components(z <= 0)
    wet_areas = shelf.areas(wet, area)
    wet_areas[0] = 0
    sea = wet.ravel() == wet_areas.argmax()
    relief = audit.relief(z, xyz)
    inland = (z > 0) & data["cont"]
    forms = {}
    for name, mask, signal, minimum in [
        ("uplift_belt", inland & (relief > 700) & (np.maximum(data["uplift"], data["belt"]) > 800),
         np.maximum(data["uplift"], data["belt"]), 65_000),
        ("plateau", inland & (z > 1050) & (relief < 700) &
         (np.maximum.reduce([data["highland"], data["uplift"], data["collision_plateau"]]) > 420), z, 95_000),
        ("basin", inland & (data["basin"] + data["foreland"] > 220) & (z < 1350)
         & (relief < 450), data["basin"] + data["foreland"], 45_000),
    ]:
        forms[name] = shape_components(mask, q, area, minimum, signal)

    cont_area = shelf.areas(labels.reshape(z.shape), area * data["cont"])
    island_types = {"continental": [], "arc": [], "hotspot": [], "other_oceanic": []}
    minimum_island = 4500 if z.shape[1] == 512 else 1300
    for i in np.flatnonzero((land_areas >= minimum_island) & (land_areas <= 1.4e6)):
        mask = labels == i
        center = unit(np.average(q[mask], axis=0, weights=area.ravel()[mask]))
        arc, hot = data["arc"].ravel()[mask].max(), data["hot"].ravel()[mask].max()
        if cont_area[i] / land_areas[i] >= .65:
            kind = "continental"
        elif arc >= 1200 and arc >= hot:
            kind = "arc"
        else:
            kind = "hotspot" if hot >= 1600 else "other_oceanic"
        island_types[kind].append({"center": coordinates(center), "area_km2": float(land_areas[i]),
                                   "arc_m": float(arc), "hotspot_m": float(hot)})
    split_islands = []
    for i in np.unique(data["fragments"]):
        if i == 0:
            continue
        parcel = data["fragments"].ravel() == i
        emergent = parcel & land
        if emergent.any():
            ids = np.unique(labels[emergent])
            split_islands.append({"fragment": int(i), "emerged_km2": float(area.ravel()[emergent].sum()),
                                  "shares_mainland": bool(np.any(land_areas[ids] > 1e6))})
    arc_islands = island_types["arc"]
    points = np.radians([r["center"] for r in arc_islands])
    chains = []
    if len(points) >= 3:
        p = np.column_stack((np.cos(points[:, 1])*np.cos(points[:, 0]),
                             np.cos(points[:, 1])*np.sin(points[:, 0]), np.sin(points[:, 1])))
        for a in range(len(p)):
            near = km(np.linalg.norm(p - p[a], axis=1)) <= 650
            if near.sum() >= 3:
                chains.append({"center": arc_islands[a]["center"], "arc_islands_within_650_km": int(near.sum())})
    return {"landforms": forms, "islands": island_types, "arc_clusters": chains,
            "hotspot_tracks": [{"kind": t["kind"], "cones": len(t["cones"])} for t in tracks],
            "emergent_fragments": split_islands,
            "peninsulas": peninsulas(z, q, area.ravel(), land, sea, topology, labels, land_areas) if with_coasts else [],
            "straits": straits(z, q, land, sea, topology) if with_coasts else []}
