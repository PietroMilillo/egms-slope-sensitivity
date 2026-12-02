"""Command line: egms-slope {los,table,blind,figure,project,summarize}."""
from __future__ import annotations

import argparse
import sys

import numpy as np

from . import geometry as geo

ASPECTS = {"N": 0, "NE": 45, "E": 90, "SE": 135, "S": 180, "SW": 225, "W": 270, "NW": 315}


def _geometries(args):
    if args.los:
        return {f"LOS ({e:+.3f}, {n:+.3f}, {u:+.3f})": np.array([e, n, u]) for e, n, u in args.los}
    return dict(geo.EXAMPLE_LOS)


def cmd_los(args):
    l = geo.los_vector(args.incidence, args.heading, args.look)
    print(f"los_east {l[0]:+.4f}  los_north {l[1]:+.4f}  los_up {l[2]:+.4f}")


def cmd_table(args):
    for label, l in _geometries(args).items():
        print(f"\n{label}\nC = l . s  (negative: downslope motion reads as motion away from the satellite)")
        print("slope " + "".join(f"{k:>7}" for k in ASPECTS))
        for b in args.slopes:
            print(f"{b:>4g}  " + "".join(f"{geo.sensitivity(l, a, b):7.2f}" for a in ASPECTS.values()))


def cmd_blind(args):
    for label, l in _geometries(args).items():
        b = geo.blind_slope(l, args.aspect)
        msg = f"C = 0 at slope {b:.1f} deg" if np.isfinite(b) else "C never reaches 0 on this aspect"
        print(f"{label}: aspect {args.aspect:g} deg -> {msg}")


def cmd_figure(args):
    from .plots import sensitivity_figure

    sensitivity_figure(_geometries(args), args.output, max_slope=args.max_slope, title=args.title)
    print(args.output)


def cmd_project(args):
    from .egms import project_points, read_egms_csv

    df = read_egms_csv(args.egms_csv, nrows=args.nrows)
    polys = None
    if args.polygons:
        import geopandas as gpd

        polys = gpd.read_file(args.polygons)
    out = project_points(df, args.dem, polys, args.id_col, args.smooth, args.min_abs_c, args.min_slope)
    out.to_csv(args.output, index=False)
    counts = out["flag"].value_counts().to_dict()
    print(f"{args.output}: {len(out)} points, flags {counts}")


def cmd_summarize(args):
    import pandas as pd

    from .egms import summarize

    pts = pd.concat([pd.read_csv(p) for p in args.projected], ignore_index=True)
    if "polygon" not in pts:
        sys.exit("summarize needs the output of 'project --polygons'")
    s = summarize(pts, args.sigma_floor, args.min_abs_c)
    s.to_csv(args.output, index=False)
    print(f"{args.output}: {len(s)} polygons, status {s['status'].value_counts().to_dict()}")


def main(argv=None):
    p = argparse.ArgumentParser(prog="egms-slope", description="Sensitivity of InSAR LOS velocities to downslope motion.")
    sub = p.add_subparsers(dest="cmd", required=True)

    def add_los(sp):
        sp.add_argument("--los", nargs=3, type=float, action="append", metavar=("E", "N", "U"),
                        help="LOS unit vector, ground to satellite (repeat for several geometries). "
                             "Default: two Sentinel-1 EGMS examples.")

    sp = sub.add_parser("los", help="LOS vector from incidence and heading")
    sp.add_argument("--incidence", type=float, required=True)
    sp.add_argument("--heading", type=float, required=True, help="flight azimuth (EGMS track_angle)")
    sp.add_argument("--look", choices=["right", "left"], default="right")
    sp.set_defaults(func=cmd_los)

    sp = sub.add_parser("table", help="C for 8 aspects and a list of slopes")
    add_los(sp)
    sp.add_argument("--slopes", type=float, nargs="+", default=[5, 10, 15, 20, 30])
    sp.set_defaults(func=cmd_table)

    sp = sub.add_parser("blind", help="slope angle at which C = 0 on a given aspect")
    add_los(sp)
    sp.add_argument("--aspect", type=float, default=180.0)
    sp.set_defaults(func=cmd_blind)

    sp = sub.add_parser("figure", help="|C| maps against aspect and slope")
    add_los(sp)
    sp.add_argument("-o", "--output", default="sensitivity.png")
    sp.add_argument("--max-slope", type=float, default=40.0)
    sp.add_argument("--title")
    sp.set_defaults(func=cmd_figure)

    sp = sub.add_parser("project", help="project an EGMS L2a/L2b CSV onto the slope")
    sp.add_argument("egms_csv")
    sp.add_argument("--dem", required=True, help="north-up DEM GeoTIFF (bare-earth DTM preferred)")
    sp.add_argument("--polygons", help="landslide polygons (any format geopandas reads)")
    sp.add_argument("--id-col", help="polygon id column")
    sp.add_argument("--smooth", type=int, default=0, help="moving-average window on the DEM, in pixels")
    sp.add_argument("--min-abs-c", type=float, default=0.2)
    sp.add_argument("--min-slope", type=float, default=5.0)
    sp.add_argument("--nrows", type=int, help="read only the first N points")
    sp.add_argument("-o", "--output", default="projected.csv")
    sp.set_defaults(func=cmd_project)

    sp = sub.add_parser("summarize", help="one row per polygon, geometries combined")
    sp.add_argument("projected", nargs="+", help="outputs of 'project --polygons'")
    sp.add_argument("--sigma-floor", type=float, default=0.0, help="minimum LOS sigma, mm/yr")
    sp.add_argument("--min-abs-c", type=float, default=0.2)
    sp.add_argument("-o", "--output", default="summary.csv")
    sp.set_defaults(func=cmd_summarize)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
