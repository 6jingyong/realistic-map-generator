"""Two half-year climate diagnostics on the accepted V0.22 topography."""
import numpy as np
from scipy.ndimage import gaussian_filter

from .grid import Grid, east, west, south, north, divergence, face_transport

SEASONS = ("boreal_summer", "boreal_winter")
SOLAR = 1361.0


def insolation(lat, declination):
    """Diurnally averaged top-of-atmosphere radiation, W m^-2."""
    h = np.arccos(np.clip(-np.tan(lat) * np.tan(declination), -1, 1))
    return np.maximum(0., SOLAR / np.pi * (
        h * np.sin(lat) * np.sin(declination)
        + np.cos(lat) * np.cos(declination) * np.sin(h)))


def half_year_radiation(lat, sign, tilt):
    # Equinox-to-equinox mean, with circular orbit and uniform solar longitude.
    orbit = (np.arange(24) + .5) * np.pi / 24
    return np.mean([insolation(lat, sign * np.arcsin(np.sin(tilt) * np.sin(x)))
                    for x in orbit], axis=0)


def wind(latitude, seasonal_offset):
    """Analytic trades, midlatitude westerlies and polar easterlies, m/s."""
    phi = np.rad2deg(latitude)
    p = np.abs(phi - seasonal_offset)
    trade = -7.2 * np.exp(-((p - 15) / 16) ** 2)
    westward = -3.7 * np.exp(-((p - 77) / 15) ** 2)
    westerly = 10.0 * np.exp(-((p - 46) / 15) ** 2)
    meridional = -np.tanh((phi - seasonal_offset) / 6) * (
        3.2 * np.exp(-((p - 12) / 16) ** 2) -
        1.0 * np.exp(-((p - 46) / 12) ** 2))
    return trade + westerly + westward, meridional


def smooth(a, grid, metres):
    return gaussian_filter(a, metres / grid.dy, mode=("nearest", "wrap"))


def zonal_fetch(wet, grid):
    """Return marine distance to west and east shores along a parallel."""
    h, w = wet.shape
    beam = np.arange(w * 3)[None, :]
    triple = np.tile(wet, (1, 3))
    previous = np.maximum.accumulate(np.where(~triple, beam, -w), axis=1)
    following = np.minimum.accumulate(np.where(~triple, beam, 4 * w)[:, ::-1], axis=1)[:, ::-1]
    westward = (beam - previous)[:, w:2*w] * grid.dx
    eastward = (following - beam)[:, w:2*w] * grid.dx
    open_rows = wet.all(axis=1)
    westward[open_rows] = eastward[open_rows] = 30e6
    return westward, eastward


def transport(sea, grid, belt_shift=0.):
    """A streamfunction whose discrete curl has closed marine boundaries."""
    lat = np.rad2deg(grid.latitude)
    dw, de = zonal_fetch(sea, grid)
    west_barrier = 1 - np.exp(-dw / 380e3)
    east_barrier = 1 - np.exp(-de / 1400e3)
    side = np.sign(lat)
    subtropics = np.exp(-((np.abs(lat) - 28 - side * belt_shift / 3) / 14) ** 2)
    subpolar = .27 * np.exp(-((np.abs(lat) - 62) / 10) ** 2)
    # Negative in the NH subtropics, giving clockwise flow. The SH is mirrored.
    profile = -np.tanh(lat / 7) * (subtropics - subpolar)
    coarse = smooth(sea * 1.0, grid, 170e3)
    psi = 240e3 * profile * west_barrier * east_barrier * coarse ** 1.5
    vertices = np.zeros((sea.shape[0] + 1, sea.shape[1]))
    nw, ne, sw, se = west(sea[:-1]), sea[:-1], west(sea[1:]), sea[1:]
    vertices[1:-1] = .25 * (west(psi[:-1]) + psi[:-1] + west(psi[1:]) + psi[1:])
    vertices[1:-1] *= nw & ne & sw & se
    e = east(vertices[:-1] - vertices[1:])
    s = east(vertices[1:]) - vertices[1:]
    dy = grid.dy
    boundary_latitude = grid.latitude - np.pi / (2 * sea.shape[0])
    boundary_dx = 2 * dy * sea.shape[0] / sea.shape[1] * np.cos(boundary_latitude)
    vface = np.divide(s, boundary_dx, out=np.zeros_like(s), where=boundary_dx > 1.)
    v_north = -0.5 * (vface + north(vface))
    v_north[0] = -0.5 * vface[0]
    u_east = .5 * (e + west(e)) / dy
    v_north *= sea
    u_east *= sea
    # Curl closes to rounding error and no diagonal land crossing is permitted.
    shore = max(float(np.abs(e[~(sea & east(sea))]).max(initial=0)),
                float(np.abs(s[~(sea & south(sea))]).max(initial=0)))
    norm = max(float(np.abs(e).max(initial=0)), float(np.abs(s).max(initial=0)), 1.)
    return e, s, u_east, v_north, {
        "relative_divergence": float(np.abs(divergence(e, s)).max()) / norm,
        "relative_shore_flux": shore / norm,
    }


def upwelling(sea, grid, u, v):
    """Ekman offshore transport proxy near a marine-facing coastal gradient."""
    shore = smooth(sea.astype(float), grid, 145e3)
    scale = 145e3 / grid.dy
    gx = .5 * (east(shore) - west(shore)) * scale
    gy = .5 * (north(shore) - south(shore)) * scale
    hemispheric = np.tanh(np.rad2deg(grid.latitude) / 6)
    offshore = hemispheric * (v * gx - u * gy)
    return sea * np.clip(offshore / 1.05, 0, 1)


def sea_temperature(sea, grid, background, e, s, up, cooling=7.5):
    target = np.broadcast_to(background, sea.shape) - cooling * up
    target = np.where(sea, np.clip(target, -1.9, 35.), 0)
    area = grid.area
    step = .33 / max(float((np.abs(e) / area + np.abs(s) / area).max()), 1e-12)
    step = min(step, 86400)
    temperature = target.copy()
    for _ in range(50):
        temperature -= (step / area) * face_transport(temperature, e, s)
        temperature += .065 * (target - temperature)
    return temperature


def vapor_transport(z, sea, grid, u, v, sst, seasonal_offset, orography=1.):
    """Conservative upwind moisture transport with ocean evaporation and rainout."""
    surface = smooth(np.maximum(z, 0.), grid, 115e3)
    dx = np.maximum(grid.dx, 31e3)
    barrier_e = (east(surface) - west(surface)) / (2 * dx)
    barrier_n = (north(surface) - south(surface)) / (2 * grid.dy)
    rise = np.maximum(u * barrier_e + v * barrier_n, 0)
    latitude = np.rad2deg(grid.latitude)
    convergence = np.exp(-((latitude - seasonal_offset) / 13) ** 2)
    storm = np.exp(-((np.abs(latitude) - 49) / 13) ** 2)
    fraction = .011 + .032 * convergence + .016 * storm + orography * np.minimum(.23, 6.5 * rise)
    evaporation = sea * (.12 + .95 * np.clip((sst + 2) / 32., 0, 1) ** 1.65)
    # Advect a physical distance per circulation step. Divide into CFL-limited
    # substeps so refinement does not shorten moisture transport over continents.
    x_rate = np.broadcast_to(9000 * u / dx, z.shape)
    y_rate = np.broadcast_to(-4500 * (v + south(v)) / grid.dy, z.shape).copy()
    y_rate[-1] = 0.
    substeps = max(1, int(np.ceil(max(float(np.abs(x_rate).max()) / .36,
                                      float(np.abs(y_rate).max()) / .27))))
    x, y = x_rate / substeps, y_rate / substeps
    rain_rate = 1. - (1. - fraction) ** (1. / substeps)
    area = grid.area
    source = evaporation * area
    each_source = source / substeps
    mass = np.zeros(z.shape)
    rain = np.zeros(z.shape)
    burn, observe = 112, 38
    for step in range(burn + observe):
        if step == burn:
            initial = float(mass.sum())
        for _ in range(substeps):
            mass -= face_transport(mass, x, y)
            mass += each_source
            released = mass * rain_rate
            mass -= released
            if step >= burn:
                rain += released
    gain = float(source.sum()) * observe
    loss = float(rain.sum())
    residual = (gain - loss - float(mass.sum()) + initial) / max(gain, 1.)
    return rain / area * (1461 / observe), {
        "relative_residual": residual,
        "ocean_evaporation_km3_per_year_equivalent": gain * (1461 / observe) / 1e12,
        "planet_rain_km3_per_year_equivalent": loss * (1461 / observe) / 1e12,
        "spin_storage_change_km3_per_year_equivalent": (float(mass.sum()) - initial) * (1461 / observe) / 1e12,
    }


def model(z, grid=None, *, tilt_degrees=23.44, cooling=7.5, orography=1.):
    grid = grid or Grid(z.shape)
    sea = grid.sea(z)
    lat = grid.latitude
    tilt = np.deg2rad(tilt_degrees)
    annual_solar = .5 * (half_year_radiation(lat, 1, tilt) + half_year_radiation(lat, -1, tilt))
    thermal_lat = 30 - 56 * np.abs(np.sin(lat)) ** 1.68
    sea_fraction = smooth(sea.astype(float), grid, 550e3)
    maritime_influence = np.clip(1.75 * sea_fraction, 0, 1)
    seasonal = []
    budgets = []
    for sign in (1, -1):
        solar = half_year_radiation(lat, sign, tilt)
        offset = sign * tilt_degrees * .34
        u, v = [np.broadcast_to(a, z.shape) for a in wind(lat, offset)]
        e, s, ce, cn, ocean_budget = transport(sea, grid, offset)
        up = upwelling(sea, grid, u, v)
        raw_sst = 29 - 32 * np.abs(np.sin(lat)) ** 1.6 + .025 * (solar - annual_solar)
        sst = sea_temperature(sea, grid, raw_sst, e, s, up, cooling=cooling)
        regional_sst = smooth(sst, grid, 550e3) / np.maximum(sea_fraction, .01)
        strength = .077 * (1.25 - .62 * maritime_influence)
        air = thermal_lat + strength * (solar - annual_solar) - 6.1e-3 * np.maximum(z, 0)
        air += .50 * maritime_influence * (regional_sst - raw_sst)
        air = np.where(sea, .8 * sst + .2 * (thermal_lat + strength * (solar - annual_solar)), air)
        rain, atmosphere = vapor_transport(z, sea, grid, u, v, sst, offset, orography=orography)
        pet = np.clip(205 + 2.0 * (solar - 130) + 36 * np.maximum(air, -10), 25, 2400)
        seasonal.append(dict(insolation=np.broadcast_to(solar, z.shape), wind_east=u,
                             wind_north=v, current_east=ce, current_north=cn, upwelling=up,
                             sea_temperature=sst, temperature=air, rain=rain, pet=pet))
        budgets.append(dict(ocean=ocean_budget, atmosphere=atmosphere))
    fields = {k: np.stack([a[k] for a in seasonal]) for k in seasonal[0]}
    t, rain = fields["temperature"], fields["rain"]
    snow = np.where(sea, 0., rain * np.clip((4 - t) / 8, 0, 1))
    melt_capacity = 95 * np.maximum(t, 0.)
    same_half = np.minimum(snow, melt_capacity)
    carry = np.maximum(snow - same_half, 0.)
    warm_half = np.minimum(carry[::-1], np.maximum(melt_capacity - same_half, 0.))
    melt = same_half + warm_half
    liquid = np.maximum(rain - snow + melt, 0.)
    available = .38 + .62 * (1 - np.exp(-liquid / 560.))
    aet = np.where(sea, 0., np.minimum(liquid, fields["pet"] * available))
    runoff = np.where(sea, 0., liquid - aet)
    fields.update(aet=aet, runoff=runoff, snowfall=snow, snowmelt=melt, snow_balance=snow-melt)
    fields["sea"] = sea
    t, p, p_e = [fields[k].mean(axis=0) for k in ("temperature", "rain", "pet")]
    ratio = p / np.maximum(p_e, 1)
    fields["vegetation"] = np.select(
        [sea, t < -6, t < 3, ratio < .33, ratio < .64,
         (t >= 19) & (ratio > 1.25), t < 10, ratio >= .9],
        [0, 1, 2, 3, 4, 5, 6, 7], default=4).astype("u1")
    return fields, budgets
