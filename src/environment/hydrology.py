"""Acyclic exterior and interior drainage on the original terrain surface."""
import heapq

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from .grid import Grid, east, west, south, north

SECONDS_YEAR = 365.25 * 86400


def neighbors(i, h, w):
    row, col = divmod(i, w)
    if row:
        yield i - w
    if row + 1 < h:
        yield i + w
    yield row*w + (col - 1) % w
    yield row*w + (col + 1) % w


def spill_graph(z, sea, grid):
    h, w = z.shape
    count = z.size
    dry = ~sea
    terrain = z.ravel()
    mask = sea.ravel()
    filled = terrain.copy()
    parent = np.full(count, -1, dtype=np.int32)
    seen = mask.copy()
    coast = np.flatnonzero(dry & (east(sea) | west(sea) | north(sea) | south(sea)))
    queue = []
    for i in coast:
        i = int(i)
        parent[i] = next(j for j in neighbors(i, h, w) if mask[j])
        filled[i] = max(0., terrain[i])
        seen[i] = True
        queue.append((filled[i], i))
    heapq.heapify(queue)
    order = []
    while queue:
        height, i = heapq.heappop(queue)
        order.append(i)
        for j in neighbors(i, h, w):
            if seen[j]:
                continue
            seen[j] = True
            parent[j] = i
            filled[j] = max(height, terrain[j])
            heapq.heappush(queue, (filled[j], j))
    if not seen.all():
        raise ValueError("Unreachable drainage cells")
    order = np.asarray(order, dtype=np.int32)
    rank = np.full(count, -1, dtype=np.int32)
    rank[order] = np.arange(len(order), dtype=np.int32)
    # Use a true downhill neighbor whenever possible. Flats follow spill order.
    adj = [west(np.arange(count).reshape(z.shape)), east(np.arange(count).reshape(z.shape)),
           north(np.arange(count).reshape(z.shape)), south(np.arange(count).reshape(z.shape))]
    distances = [grid.dx.ravel(), grid.dx.ravel(), np.array([grid.dy]), np.array([grid.dy])]
    best = np.zeros(count)
    rows = np.arange(count) // w
    for link, spacing in zip(adj, distances):
        j = link.ravel()
        height = np.where(mask[j], 0., filled[j])
        d = spacing[rows] if len(spacing) > 1 else spacing[0]
        slope = (filled - height) / np.maximum(d, 1.)
        update = ~mask & (rank[j] < rank) & (slope > best)
        parent[update] = j[update]
        best[update] = slope[update]
    assert np.all(rank[parent[order]] < rank[order])
    return filled, parent, order


def lake_spills(z, fill, parent, order, sea):
    """Join a continuous depression at a shared spill height into one lake."""
    h, w = z.shape
    depression = ((fill - z.ravel()) > .5) & ~sea.ravel()
    cells = np.flatnonzero(depression)
    if not len(cells):
        return {}, order
    index = np.full(z.size, -1, dtype=np.int32)
    index[cells] = np.arange(len(cells))
    rank = np.full(z.size, -1, dtype=np.int32)
    rank[order] = np.arange(len(order))
    grid = np.arange(z.size).reshape(z.shape)
    i = np.arange(len(cells))
    x_edges, y_edges = [], []
    for nbr in (east(grid), south(grid)):
        j = nbr.ravel()[cells]
        valid = depression[j] & (np.abs(fill[cells] - fill[j]) <= .25)
        x_edges.append(i[valid])
        y_edges.append(index[j[valid]])
    x, y = np.concatenate(x_edges), np.concatenate(y_edges)
    graph = csr_matrix((np.ones(len(x)),(x,y)),shape=(len(cells),len(cells)))
    _, group = connected_components(graph,directed=False)
    members = {}
    cell_group = np.full(z.size, -1, dtype=np.int32)
    cell_group[cells] = group
    for i,g in zip(cells,group):
        members.setdefault(int(g),[]).append(int(i))

    groups = {}
    assigned = np.zeros(z.size,dtype=bool)
    for group_id, nodes in members.items():
        root = min(nodes,key=lambda i:rank[i])
        groups[root] = nodes
        queue = [root]
        assigned[root] = True
        for i in queue:
            for j in neighbors(i,h,w):
                if cell_group[j] == group_id and not assigned[j]:
                    assigned[j] = True
                    parent[j] = i
                    queue.append(j)
    ocean = sea.ravel()
    links = order[ocean[parent[order]]].tolist()
    for i in links:
        links.extend(j for j in neighbors(i,h,w) if parent[j] == i)
    if len(links) != len(order):
        raise ValueError("Basin unification left a cyclic or unreachable receiver")
    return groups, np.asarray(links,dtype=np.int32)


def lake_extent(cells, heights, demand, inflow):
    """Fill lowest cells first against extra lake evaporation demand."""
    order = np.argsort(heights[cells], kind="stable")
    cells = np.asarray(cells, dtype=np.int32)[order]
    target = demand[cells]
    total = float(target.sum())
    if inflow <= 0:
        return cells, np.zeros(len(cells)), 0.
    if inflow >= total:
        return cells, np.ones(len(cells)), total
    prefix = np.cumsum(target)
    used = np.arange(len(target)) < np.searchsorted(prefix, inflow, side="right")
    fractions = used.astype(float)
    i = int(used.sum())
    fractions[i] = (inflow - (prefix[i-1] if i else 0.)) / target[i]
    return cells, fractions, inflow


def delta_candidate(dry_flow, catch_area, slope, height, shelf_fraction, coastal_energy, sediment):
    """Low-gradient, sediment-fed, sheltered large mouth potential."""
    return (dry_flow >= 220 and catch_area >= 40_000 and slope <= 1.35
            and height <= 150 and shelf_fraction >= .45 and coastal_energy <= .78
            and sediment >= 160)


def routing(z, climate, grid=None):
    grid = grid or Grid(z.shape)
    h, w = z.shape
    area = grid.area.ravel()
    sea = climate["sea"]
    wet = sea.ravel()
    fill, parent, order = spill_graph(z, sea, grid)
    surface = z.ravel()
    groups, order = lake_spills(z, fill, parent, order, sea)
    receive = parent.copy()
    source = climate["runoff"].reshape(2, -1) * (area / (1000 * SECONDS_YEAR))
    aet = climate["aet"].reshape(2, -1)
    pet = climate["pet"].reshape(2, -1)
    open_water = np.clip((climate["temperature"].reshape(2,-1) + 2) / 7, 0, 1)
    demand = (np.maximum(pet - aet, 0.)*open_water).mean(axis=0) * area / (1000 * SECONDS_YEAR)
    flow = source.copy()
    origin = np.where(wet, 0., area / 1e6)
    catch_area = origin.copy()
    local_relief = np.maximum.reduce([abs(z-east(z)), abs(z-west(z)), abs(z-north(z)), abs(z-south(z))])
    sediment = source.mean(axis=0) * (.10 + .0016 * np.minimum(local_relief.ravel(), 2500))
    frac = np.zeros(z.size)
    lakes = np.zeros(z.size, dtype=np.uint8)
    terminal_root = np.zeros(z.size, dtype=bool)
    sea_sink = np.zeros(2)
    retained = np.zeros(2)
    lake_list = []
    for i in order[::-1]:
        if i in groups:
            inflow = float(flow[:, i].mean())
            cells, fractions, loss = lake_extent(np.array(groups[i]), surface, demand, inflow)
            if inflow > 0:
                ratio = min(1., loss / inflow)
                terminal = loss >= inflow
                frac[cells] = fractions
                lakes[cells[fractions > 0]] = 1 if terminal else 2
                amount = flow[:, i] * ratio
                retained += amount
                flow[:, i] -= amount
                sediment[i] *= 0 if terminal else .30
                if terminal:
                    terminal_root[i] = True
                    receive[i] = -1
                flooded = float((area[cells] * fractions).sum() / 1e6)
                if flooded >= 100:
                    lake_list.append({"root": int(i), "type": "terminal" if terminal else "overflow",
                                      "surface_km2": flooded, "inflow_m3_s": inflow,
                                      "overflow_m3_s": float(flow[:, i].mean()),
                                      "spills_at_m": float(fill[i])})
        j = receive[i]
        if j < 0:
            continue
        if wet[j]:
            sea_sink += flow[:, i]
        else:
            flow[:, j] += flow[:, i]
            catch_area[j] += catch_area[i]
            sediment[j] += sediment[i]

    # Basin identifiers remain global when a view is cropped.
    basin = np.zeros(z.size, dtype=np.int32)
    outlet = np.zeros(z.size, dtype=np.uint8)
    tags = np.zeros(z.size, dtype=np.uint8)
    orders = np.zeros(z.size, dtype=np.uint8)
    tributaries = np.zeros(z.size, dtype=np.uint8)
    maximum = np.zeros(z.size, dtype=np.uint8)
    slope = np.zeros(z.size)
    mean_flow = flow.mean(axis=0)
    dry_flow = flow.min(axis=0)
    river = (mean_flow >= 32) & (catch_area >= 2400) & ~wet
    perennial = river & (dry_flow >= 13)
    tags[river] |= 1
    tags[perennial] |= 16
    dx = grid.dx.ravel()
    for i in order:
        j = receive[i]
        if j < 0 or wet[j]:
            basin[i] = i + 1
            outlet[i] = 2 if terminal_root[i] else 1
        else:
            basin[i] = basin[j]
        # Use a downstream average over at least 90 km, up to a receiver.
        k, length = i, 0.
        while receive[k] >= 0 and length < 90e3:
            nxt = receive[k]
            length += dx[k // w] if nxt // w == k // w else grid.dy
            k = nxt
            if wet[k]:
                break
        end = 0. if wet[k] else surface[k]
        slope[i] = max(0., surface[i] - end) / max(length/1000, 1.)
        if (perennial[i] and dry_flow[i] >= 190 and mean_flow[i] >= 420
                and catch_area[i] >= 15000 and slope[i] <= 1.7 and lakes[i] == 0
                and (outlet[i] == 1 or (j >= 0 and tags[j] & 2))):
            tags[i] |= 2

    for i in order[::-1]:
        if not river[i]:
            continue
        order_here = max(1, int(maximum[i]) + (tributaries[i] >= 2))
        orders[i] = order_here
        j = receive[i]
        if j < 0 or not river[j]:
            continue
        if order_here > maximum[j]:
            maximum[j] = order_here
            tributaries[j] = 1
        elif order_here == maximum[j]:
            tributaries[j] = min(2, tributaries[j] + 1)

    low = (slope <= 1.1) & (local_relief.ravel() <= 270) & ~wet
    near = river.reshape(z.shape)
    by_channel = (near | east(near) | west(near) | north(near) | south(near)).ravel()
    tags[low & by_channel & (lakes == 0)] |= 4

    mouths = []
    wind_speed = np.hypot(climate["wind_east"], climate["wind_north"]).mean(axis=0)
    sea_speed = np.hypot(climate["current_east"], climate["current_north"]).mean(axis=0)
    for i in np.flatnonzero((outlet == 1) & river):
        r, c = divmod(int(i), w)
        dy = min(5, max(1, int(round(160e3 / grid.dy))))
        step_x = min(9, max(1, int(round(160e3 / max(dx[r], grid.dy/3)))))
        row = np.arange(max(0, r - dy), min(h, r + dy + 1))
        col = np.arange(c - step_x, c + step_x + 1) % w
        box = np.ix_(row, col)
        local_sea = sea[box]
        depth = z[box][local_sea]
        shelf = float(np.mean(depth >= -210)) if len(depth) else 0.
        exposure = float(local_sea.mean())
        energy = float(.55 * exposure * (np.mean(wind_speed[box]) / 8)
                       + .45 * np.mean(sea_speed[box][local_sea])) if len(depth) else 1.
        delta = delta_candidate(dry_flow[i], catch_area[i], slope[i], surface[i],
                                shelf, energy, sediment[i])
        if delta:
            tags[i] |= 8
        mouths.append(dict(cell=int(i), basin=int(basin[i]), mean_m3_s=float(mean_flow[i]),
                           dry_m3_s=float(dry_flow[i]), area_km2=float(catch_area[i]),
                           reach_slope_m_km=float(slope[i]), shelf_fraction=shelf,
                           energy_index=energy, sediment_index=float(sediment[i]),
                           navigable=bool(tags[i] & 2), delta_potential=bool(delta)))

    total = source.sum(axis=1)
    relative_error = (total - sea_sink - retained) / np.maximum(total, 1.)
    assert np.all(basin[order] > 0)
    routed = receive[order]
    assert np.all((routed == -1) | (routed >= 0))
    assert np.all(((tags[order] & 2) == 0) |
                  ((routed >= 0) & (wet[routed] | ((tags[routed] & 2) != 0))))
    data = dict(
        receiver=receive.reshape(z.shape), basin=basin.reshape(z.shape),
        outlet=outlet.reshape(z.shape), lake=lakes.reshape(z.shape),
        lake_fraction=frac.reshape(z.shape), channel=tags.reshape(z.shape),
        strahler=orders.reshape(z.shape), slope=slope.reshape(z.shape),
        discharge=flow.reshape(2, *z.shape), catchment=catch_area.reshape(z.shape),
        sediment=sediment.reshape(z.shape))
    local_arid = climate["rain"].mean(axis=0).ravel() < 230
    d = dict(
        seasonal_runoff_m3_s=total.tolist(), seasonal_ocean_export_m3_s=sea_sink.tolist(),
        seasonal_lake_evaporation_m3_s=retained.tolist(), relative_routing_residual=relative_error.tolist(),
        mouths=sorted(mouths, key=lambda m: -m["mean_m3_s"]),
        lakes=sorted(lake_list, key=lambda l: -l["surface_km2"]),
        counts={
            "river_cells": int(river.sum()),
            "perennial_cells": int(perennial.sum()),
            "perennial_in_dry_climate": int((perennial & local_arid).sum()),
            "perennial_in_dry_climate_importing_water": int((perennial & local_arid &
                (mean_flow > 2 * source.mean(axis=0))).sum()),
            "navigable_cells": int(np.count_nonzero(tags & 2)),
            "navigable_mouths": sum(m["navigable"] for m in mouths),
            "delta_candidates": sum(m["delta_potential"] for m in mouths),
            "closed_basin_outlets": int(terminal_root.sum()),
            "overflow_lakes_ge_100_km2": sum(l["type"] == "overflow" for l in lake_list),
            "terminal_lakes_ge_100_km2": sum(l["type"] == "terminal" for l in lake_list),
            "max_strahler": int(orders.max()),
        })
    return data, d
