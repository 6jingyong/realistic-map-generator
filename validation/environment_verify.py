"""Independent verification of shipped fields and frozen cross-width criteria."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from environment_cli import accepted, digest
from environment.grid import Grid
from environment_strategy import freshwater_access

P = json.loads((ROOT/"validation/protocol-v23.json").read_text())


def field_checks(data, report):
    s = data["sea"].ravel()
    land = ~s
    n, w = s.size, report["width"]
    ids = np.arange(n)
    r = data["receiver"].ravel()
    b = data["basin"].ravel()
    tags = data["channel"].ravel()
    q = data["discharge"].reshape(2,-1)
    lake = data["lake_fraction"].ravel()
    assert np.all(np.isfinite(q)) and q.min(initial=0)>=0 and ((lake>=0)&(lake<=1)).all()
    assert np.all((r>=-1)&(r<n))
    v = r>=0
    iy,ix = ids[v]//w, ids[v]%w
    jy,jx = r[v]//w,r[v]%w
    dx = np.minimum(abs(ix-jx), w-abs(ix-jx))
    assert np.all(abs(iy-jy)+dx==1)
    assert np.all(r[s]==-1)
    hit_sea = (r>=0)&s[r]
    stop = (r<0)|hit_sea
    # Pointer jumping is independent of the priority-flood processing order.
    reach = np.where(stop,ids,r)
    for _ in range(int(np.ceil(np.log2(n)))+1):
        reach = reach[reach]
    assert np.all(stop[reach[land]])
    assert np.array_equal(b[land]-1,reach[land]) and np.all(b[s]==0)
    nav = tags&2!=0
    assert np.all(hit_sea[nav]|((r[nav]>=0)&(tags[r[nav]]&2!=0)))
    assert np.all((data["lake"].ravel()==0)|(lake>0))
    exported = q[:,hit_sea].sum(axis=1,dtype="f8")
    assert np.allclose(exported, report["hydrology"]["seasonal_ocean_export_m3_s"], rtol=2e-7, atol=1e-6)
    rain, et, runoff, snow = [data[k].reshape(2,-1)[:,land].astype(float)
                              for k in ("rain","aet","runoff","snow_balance")]
    assert np.all(rain>=0)&np.all(et>=0)&np.all(runoff>=0)
    assert snow.mean(axis=0).min(initial=0.) > -.002
    assert np.max(abs(rain-et-runoff-snow),initial=0.) < .002
    grid=Grid(data["sea"].shape)
    area = grid.area
    segment = (data["channel"] & 2) > 0
    perp = (tags&16)!=0
    lengths = np.where(r//w == ids//w, grid.dx.ravel()[ids//w],grid.dy)/1000
    freshwater = freshwater_access(data["channel"],data["lake"],data["sea"])
    assert not np.any(freshwater[data["sea"] | (data["lake"]==1)])
    return dict(land_basins=int(len(np.unique(b[land]))), terminal_outlets=int(np.count_nonzero(data["outlet"]==2)),
                nav_cells=int(nav.sum()), any_downstream_navigation=bool(nav.any()),
                water_access_candidate_area_km2=float(area[freshwater>0].sum()/1e6),
                navigable_reach_length_km=float(lengths[nav&(r>=0)].sum()),
                perennial_reach_length_km=float(lengths[perp&(r>=0)].sum()),
                navigation_area_proxy_km2=float(area[segment].sum()/1e6),
                maximum_abs_float32_land_balance_mm_yr=float(np.max(abs(rain-et-runoff-snow),initial=0.)))


def run(climate, datadir, heldout):
    c = P["criteria"]
    records = []
    for group in ("development","regression","held_out"):
        sources = heldout if group=="held_out" else datadir
        for seed in P[group]:
            mode=accepted(sources,seed)
            verifications={}
            for w in P["widths"]:
                stem=f"{mode}-{seed}-{w}"
                base=sources/f"{stem}.npz"
                report=json.loads((climate/f"{stem}.environment.json").read_text())
                assert report["terrain_sha256"]==digest(base)
                assert report["local_land_water_error_mm_yr"]<1e-9
                assert max(abs(s["atmosphere"]["relative_residual"]) for s in report["moisture"]) < c["atmosphere_and_surface_budget_relative_error_max"]
                assert max(abs(e) for e in report["hydrology"]["relative_routing_residual"]) < c["atmosphere_and_surface_budget_relative_error_max"]
                assert max(abs(v) for s in report["moisture"] for v in s["ocean"].values()) < c["coast_flux_and_divergence_relative_error_max"]
                with np.load(climate/f"{stem}.environment.npz") as field:
                    detail=field_checks(field,report)
                verifications[w]={"climate":report["climate"],"hydrology":report["hydrology"]["counts"],
                    "performance":report["wall_seconds"],**detail}
            old,new=(verifications[w]["climate"] for w in P["widths"])
            margins={}
            for k in c["required_primary_metrics_cross_width"]:
                a,b=old[k],new[k]
                end="_absolute" if k.endswith("_c") else "_relative"
                delta=abs(a-b) if end=="_absolute" else abs(a-b)/max(abs(a),abs(b),1.)
                limit=c["cross_width_tolerance"][k+end]
                margins[k]={"difference":delta,"limit":limit,"pass":delta<=limit}
            records.append(dict(group=group,seed=seed,terrain_mode=mode,metrics=verifications,
                                resolution_comparisons=margins,pass_resolution=all(r["pass"] for r in margins.values())))
    return records


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("climate",type=Path)
    parser.add_argument("terrain",type=Path)
    parser.add_argument("heldout",type=Path)
    a=parser.parse_args()
    print(json.dumps(run(a.climate,a.terrain,a.heldout),indent=2))
