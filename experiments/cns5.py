"""Validated input for C4a. No network access unless explicitly requested.

Golovin et al. (2023), corrected CNS5, CDS VizieR J/A+A/670/A19/cns5,
https://doi.org/10.26093/cds/vizier.36700019. See literature/notes/sky.md.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np

DEFAULT = Path(".local/cns5.tsv")
FIELDS = ("CNS5", "NComp", "P?", "RAJ2000", "DEJ2000", "Epoch", "plx", "e_plx",
          "pmRA", "pmDE", "RV")
UNITS = ("", "", "", "deg", "deg", "yr", "mas", "mas", "mas/yr", "mas/yr", "km/s")
TABLE = "J/A+A/670/A19/cns5"
REQUEST = "https://vizier.idia.ac.za/viz-bin/asu-tsv?" + urlencode(
    {"-source": TABLE, "-out.max": 6000, "-out": ",".join(FIELDS)})
EXPECTED = "c19e051b13047b8e670b6996b7b7dd0b341255189cdbdf9c5706eb6ab9f31758"
ARCSEC = math.pi / (180 * 3600)
KM_S_PC_YR = 365.25 * 86400 / (149597870.7 / ARCSEC)


def decode(data: bytes) -> tuple[np.ndarray, str]:
    """Check header, units and fields. Canonical ID order independent of server layout."""
    lines = data.decode("utf8").splitlines()
    if not any(s.strip() == "#Name: " + TABLE for s in lines):
        raise ValueError("unexpected table, need CNS5 from VizieR")
    rows = list(csv.reader((s for s in lines if s.strip() and not s.startswith("#")),
                           delimiter="\t"))
    if len(rows) < 4 or tuple(rows[0]) != FIELDS:
        raise ValueError("missing or changed columns")
    if tuple(s.strip() for s in rows[1]) != UNITS:
        raise ValueError("changed units")
    if len(rows[2]) != len(FIELDS) or any(set(c) != {"-"} for c in rows[2]):
        raise ValueError("missing ASU field widths")
    if any(len(row) != len(FIELDS) for row in rows[3:]):
        raise ValueError("unequal column counts")
    a = np.array([[float(c) if c.strip() else np.nan for c in row] for row in rows[3:]])
    a = a[np.argsort(a[:, 0])]
    ids, mult, primary, ra, dec, epoch, plx, err, pmra, pmdec, rv = a.T
    if (not np.isfinite(ids).all() or np.any(ids != np.floor(ids))
            or len(np.unique(ids)) != len(ids) or ids[0] != 0):
        raise ValueError("entries must have unique integer IDs and include the Sun")
    if not np.isnan(a[0, 3:]).all():
        raise ValueError("solar entry unexpectedly has astrometry")
    if (not np.isfinite(a[1:, 3:10]).all() or np.isinf(rv).any()
            or not np.isin(primary, [0, 1]).all()
            or not np.isin(mult[~np.isnan(mult)], np.arange(2, 7)).all()
            or (ra < 0).any() or (ra >= 360).any() or (np.abs(dec) > 90).any()
            or (plx <= 0).any() or (err <= 0).any()):
        raise ValueError("unexpected astrometry or flags")
    canonical = "".join("\t".join(str(float(c)) if np.isfinite(c) else "" for c in row)
                        + "\n" for row in a)
    return a, hashlib.sha256(canonical.encode("ascii")).hexdigest()


def verify(data: bytes) -> np.ndarray:
    rows, digest = decode(data)
    if digest != EXPECTED or len(rows) != 5909:
        raise ValueError(f"catalogue changed, compare versions before reanalysis "
                         f"({len(rows)} rows, digest {digest})")
    return rows[1:]  # remove the solar entry before inversion


def coordinates(rows: np.ndarray, epoch: float | None = None,
                plx: np.ndarray | None = None) -> np.ndarray:
    """Nominal Cartesian pc, optionally propagate rectilinearly to a common epoch.

    The supplied pmRA already includes cos(dec). Missing radial rates set to zero
    for this sensitivity check only. No light-time or orbital correction.
    """
    _, _, _, ra, dec, base, parallax, _, pmra, pmdec, rv = rows.T
    parallax = parallax if plx is None else np.asarray(plx, float)
    if parallax.shape != ra.shape or not np.isfinite(parallax).all() or (parallax <= 0).any():
        raise ValueError("positive parallaxes required")
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    direction = np.column_stack((np.cos(ra)*np.cos(dec), np.sin(ra)*np.cos(dec),
                                 np.sin(dec)))
    distance = (1000.0/parallax)[:, None]
    at_base = distance*direction
    if epoch is None:
        return at_base
    east = np.column_stack((-np.sin(ra), np.cos(ra), np.zeros_like(ra)))
    north = np.cross(direction, east)
    drift = (pmra[:, None]*east + pmdec[:, None]*north) * (distance * ARCSEC / 1000.)
    drift += np.nan_to_num(rv)[:, None]*KM_S_PC_YR*direction
    return at_base + (epoch-base)[:, None]*drift


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true",
                   help="one public VizieR request, do not replace any existing file")
    p.add_argument("--path", type=Path, default=DEFAULT)
    args = p.parse_args()
    if args.fetch and not args.path.exists():
        req = Request(REQUEST, headers={"User-Agent": "ProjectGenesis-SpaceReview/1.0 (academic research)"})
        with urlopen(req,timeout=90) as r:
            data = r.read(2_000_001)
        if len(data) > 2_000_000:
            raise ValueError("response larger than expected")
        verify(data)
        args.path.parent.mkdir(parents=True,exist_ok=True)
        with args.path.open("xb") as f:
            f.write(data)
    data = args.path.read_bytes()
    a = verify(data)
    print(f"{len(a)} non-Solar entries, {(a[:,6]>=40).sum()} within nominal 25 pc")
    print("file SHA-256",hashlib.sha256(data).hexdigest())
    print("canonical SHA-256",EXPECTED)


if __name__=="__main__":
    main()
