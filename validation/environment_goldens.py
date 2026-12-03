"""Mechanism controls inspired by real geography, on synthetic geometry."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from environment.grid import Grid
from environment.climate import (half_year_radiation, model, sea_temperature, transport,
                                 upwelling, vapor_transport, wind as zonal_wind)
from environment.hydrology import delta_candidate, routing, spill_graph, SECONDS_YEAR


def at(grid, latitude):
    return int(np.argmin(abs(np.rad2deg(grid.latitude[:, 0]) - latitude)))


def climate_controls():
    g = Grid((96, 192))
    lat = g.latitude
    solar_n = half_year_radiation(lat, 1, np.deg2rad(23.44))
    solar_s = half_year_radiation(lat, -1, np.deg2rad(23.44))
    assert np.allclose(solar_n, solar_s[::-1], atol=1e-9)
    assert solar_n[at(g, 70), 0] > 7 * solar_s[at(g, 70), 0]
    assert solar_n[at(g, 1), 0] > 350
    assert np.array_equal(half_year_radiation(lat, 1, 0), half_year_radiation(lat, -1, 0))

    box = np.zeros(g.shape, dtype=bool)
    box[12:84, 28:156] = True
    e, s, u, v, diag = transport(box, g)
    north, south = at(g, 29), at(g, -29)
    assert u[at(g, 42), 88] > 0 and u[at(g, 13), 88] < 0
    assert u[at(g, -42), 88] > 0 and u[at(g, -13), 88] < 0
    assert v[north, 30] > 0 and v[north, 151] < 0
    assert v[south, 30] < 0 and v[south, 151] > 0
    assert abs(v[north, 30]) > abs(v[north, 151])
    assert diag["relative_shore_flux"] < 1e-12 and diag["relative_divergence"] < 1e-12

    west_sea = np.zeros(g.shape, dtype=bool)
    west_sea[:, :90] = True
    zero = np.zeros(g.shape)
    alongshore = np.full(g.shape, 5.)
    up = upwelling(west_sea, g, zero, alongshore)
    r = at(g, -21)
    assert up[r, 89] > .35 and up[at(g, 21),89] == 0
    ec, sc, _, _, _ = transport(west_sea, g)
    normal = sea_temperature(west_sea, g, np.full((96, 1), 25.), ec, sc, up, cooling=0.)
    cooled = sea_temperature(west_sea, g, np.full((96, 1), 25.), ec, sc, up, cooling=7.5)
    land_z = np.where(west_sea, -500., 80.)
    inflow_wind = np.full(g.shape, 9.)
    p0, _ = vapor_transport(land_z, west_sea, g, inflow_wind, zero, normal, -8, orography=0.)
    p1, _ = vapor_transport(land_z, west_sea, g, inflow_wind, zero, cooled, -8, orography=0.)
    coastal = (slice(r-3, r+4), slice(90, 95))
    cold_loss = float(100 * (1 - p1[coastal].mean() / p0[coastal].mean()))
    assert normal[r, 89] - cooled[r, 89] > 2 and cold_loss > .6

    sea = np.ones(g.shape, dtype=bool)
    sea[:, 66:126] = False
    flat = np.where(sea, -700., 80.)
    # The Southern Hemisphere ridge stands east of the lee transect.
    x = np.arange(192)[None, :]
    ridge = flat + (~sea) * 3650 * np.exp(-((x - 108) / 3.4)**2)
    wind = np.full(g.shape, -11.)
    vapour = np.where(sea, 26., 0.)
    plain, _ = vapor_transport(ridge, sea, g, wind, zero, vapour, -8, orography=0.)
    shadow, _ = vapor_transport(ridge, sea, g, wind, zero, vapour, -8, orography=1.)
    windward = (slice(r-2, r+3), slice(109, 114))
    lee = (slice(r-2, r+3), slice(98, 103))
    assert shadow[windward].mean() > 1.3 * plain[windward].mean()
    assert shadow[lee].mean() < .9 * plain[lee].mean()
    phases = []
    for offset in (+8,-8):
        u, v = [np.broadcast_to(a,g.shape) for a in zonal_wind(g.latitude,offset)]
        phases.append(vapor_transport(flat,sea,g,u,v,vapour,offset,orography=0.)[0])
    winter_rain, summer_rain = phases
    sample = (slice(at(g,-8)-1,at(g,-8)+2),slice(118,125))
    assert summer_rain[sample].mean() > 2 * winter_rain[sample].mean()
    raised, _ = model(ridge, g)
    dz = ridge[r,108] - ridge[r,102]
    assert (raised["temperature"][:,r,102] - raised["temperature"][:,r,108]).mean() > .005*dz
    assert raised["snow_balance"].sum(axis=0).min(initial=0.) > -1e-7
    assert np.any(raised["snowfall"]>0)
    assert np.any(raised["snowmelt"]>0)
    return {"orbital_symmetric": True, "opposite_gyres": True, "west_stronger_east": True,
            "ocean_divergence": diag, "offshore_cooling_c": float(normal[r,89] - cooled[r,89]),
            "cold_coast_precipitation_reduction_pct": cold_loss,
            "orographic_windward_ratio": float(shadow[windward].mean()/plain[windward].mean()),
            "orographic_lee_ratio": float(shadow[lee].mean()/plain[lee].mean()),
            "seasonal_itcz_response": True, "lapse_rate": True, "snow_accumulation_and_melt": True}


def forcing(z, rain, runoff, pet):
    g = Grid(z.shape)
    sea = g.sea(z)
    zero = np.zeros((2, *z.shape))
    as_2 = lambda x: np.broadcast_to(np.where(sea, 0., x), (2, *z.shape)).copy()
    return dict(sea=sea, runoff=as_2(runoff), pet=as_2(pet), aet=as_2(np.maximum(0., rain-runoff)),
                rain=as_2(rain), temperature=zero+20., wind_east=zero, wind_north=zero, current_east=zero, current_north=zero)


def hydrology_controls():
    z = np.full((64, 128), -1600.)
    z[18:48, 35:98] = 500
    z[28:39,48:73] = 50
    dry, d = routing(z, forcing(z, 60., 9., 1580.))
    wet, w = routing(z, forcing(z, 1900., 1700., 310.))
    assert d["counts"]["terminal_lakes_ge_100_km2"] == 1
    assert w["counts"]["overflow_lakes_ge_100_km2"] == 1
    assert max(abs(x) for x in d["relative_routing_residual"]+w["relative_routing_residual"]) < 1e-12
    assert np.max(wet["lake_fraction"]) == 1 and np.min(dry["lake_fraction"]) == 0
    # A one-cell-wide ridge across the dateline drains through its nearest low end.
    seam = np.full((64, 128), -1500.)
    seam[30:35, [125,126,127,0,1,2]] = 1200
    seam[32, [125,126,127,0,1,2]] = [300,240,180,120,70,25]
    g = Grid(seam.shape)
    _, parent, visits = spill_graph(seam, g.sea(seam), g)
    assert parent[32*128+127] == 32*128
    ranks = np.full(seam.size,-1, dtype=int)
    ranks[visits] = np.arange(len(visits))
    assert np.all(ranks[parent[visits]] < ranks[visits])
    # Fork geometry with exact source rates at two named upstream cells.
    branch = np.full((64, 128), -150.)
    branch[24:39, 2:26] = 2600
    branch[31,2:18] = np.arange(16) * 10 + 10
    branch[29:31,14] = [184,171]
    branch[32:34,14] = [173,185]
    flow = np.zeros(branch.shape)
    area = Grid(branch.shape).area
    for r in (29,33):
        flow[r,14] = 3800 * 1000 * SECONDS_YEAR / area[r,14]
    rivers, record = routing(branch, forcing(branch, flow, flow, 0))
    assert rivers["strahler"][31,14] == 2
    assert np.allclose(rivers["discharge"][:,31,2], 7600)
    assert record["counts"]["perennial_in_dry_climate_importing_water"] > 0
    assert record["counts"]["navigable_mouths"] >= 1
    yes = delta_candidate(2200, 220000, .22, 35, .76, .20, 1600)
    cliffs = delta_candidate(2200, 220000, 3.1, 390, .15, 1.1, 1600)
    no_load = delta_candidate(2200, 220000, .22, 35, .76, .20, 10)
    assert yes and not cliffs and not no_load
    return {"terminal_count": d["counts"]["terminal_lakes_ge_100_km2"],
            "overflow_count": w["counts"]["overflow_lakes_ge_100_km2"],
            "two_tributaries_outflow_m3_s": float(rivers["discharge"][0,31,2]),
            "junction_strahler": int(rivers["strahler"][31,14]),
            "east_west_dateline_link": True, "arid_throughflow": True,
            "low_gradient_depositional_candidate": yes, "rocky_or_low_sediment_rejected": True}


if __name__ == "__main__":
    print(json.dumps({"climate": climate_controls(), "hydrology": hydrology_controls()}, indent=2))
