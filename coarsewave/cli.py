"""Command line.

    coarsewave FOLDER [--profile NAME] [--fibers A,B,C] [--ref A] [--out DIR]
                      [--resolution R] [--cavity-mm MIN MAX] [--independent]
    coarsewave-gui [--folder FOLDER] [--port 8770] [--no-browser]
"""
from __future__ import annotations

import argparse
import sys

from .log import log
from .session import Session


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="coarsewave",
        description="Wavelength solution of every fiber from one FP and one HC exposure, "
                    "the FP cavity being found from the data.")
    ap.add_argument("folder", help="folder with the e2ds/e2dsff HC and FP files")
    ap.add_argument("--profile", help="instrument profile (default: from the INSTRUME keyword)")
    ap.add_argument("--fibers", help="comma separated fibers (default: all paired)")
    ap.add_argument("--ref", help="fiber solved first, whose cavity starts the others")
    ap.add_argument("--out", default="", help="output folder (default FOLDER/coarsewave_output)")
    ap.add_argument("--wave", nargs=2, type=float, metavar=("FIRST", "LAST"),
                    help="central wavelengths (nm) of the first and last orders")
    ap.add_argument("--wave-tol", type=float, help="fractional tolerance on those")
    ap.add_argument("--resolution", type=float, help="approximate resolving power")
    ap.add_argument("--no-resolution", action="store_true",
                    help="ignore the profile's resolving power (wider cavity search)")
    ap.add_argument("--cavity-mm", nargs=2, type=float, metavar=("MIN", "MAX"),
                    help="prior range of the cavity D = 2nd (mm), if known")
    ap.add_argument("--sign", choices=("auto", "-1", "+1", "1"), default="auto",
                    help="wavelength along x within an order: -1 grows with x, +1 falls "
                         "(auto: from the FP period, checked)")
    ap.add_argument("--independent", action="store_true",
                    help="solve every fiber blind (no shared cavity)")
    args = ap.parse_args(argv)

    ses = Session()
    st = ses.scan(args.folder)
    if args.profile:
        if args.profile not in ses.profiles:
            log(f"unknown profile {args.profile}; known: {', '.join(ses.profiles)}", "error")
            return 2
        ses.profile_name = args.profile
        ses.profile = dict(ses.profiles[args.profile])
    prof = dict(ses.profile)
    if args.wave:
        prof["wave_first"], prof["wave_last"] = args.wave
    if args.wave_tol:
        prof["wave_tol"] = args.wave_tol
    if args.resolution:
        prof["resolution"] = args.resolution
    if args.no_resolution:
        prof["resolution"] = None
    if args.cavity_mm:
        prof["cavity_mm"] = list(args.cavity_mm)
    if args.sign != "auto":
        prof["sign"] = int(args.sign)
    fibers = args.fibers.split(",") if args.fibers else sorted(ses.pairs)
    if not fibers:
        log("no fiber has both an HC and an FP exposure in this folder", "error")
        return 1
    ref = args.ref or fibers[0]
    ses.run(fibers, ref, prof, independent=args.independent, background=False)
    if ses.error:
        return 1
    ses.save(args.out)
    return 0


def gui(argv=None) -> int:
    from .gui.server import main as serve
    return serve(argv)


if __name__ == "__main__":
    sys.exit(main())
