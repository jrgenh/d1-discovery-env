"""The clinics beyond D1, in the order they are numbered for the agent.

Adding a disease: write a Clinic subclass and add it here with a person-ID prefix (one capital letter not used by
D1's P, H and V).
"""
from __future__ import annotations

import random

from ..rng import h
from .base import Clinic, child_mt
from .cisreg import CisregClinic
from .denovo import DenovoClinic
from .dosage import DosageClinic
from .digenic import DigenicClinic
from .hijack import HijackClinic
from .imprint import ImprintClinic
from .mito import MitoClinic
from .pseudo import PseudoClinic
from .splice import SpliceClinic

REGISTRY = [("D2", "B", MitoClinic), ("D3", "C", HijackClinic), ("D4", "E", DigenicClinic),
            ("D5", "F", DenovoClinic), ("D6", "J", ImprintClinic),
            ("D7", "K", SpliceClinic), ("D8", "L", DosageClinic),
            ("D9", "M", CisregClinic), ("D10", "N", PseudoClinic)]


def make_clinics(w):
    """Instantiate every clinic and draw its part of the genome (on build and on load)."""
    subseeds = w.spec.get("subseeds", {})
    w.clinics = {}
    w.taken_genes = set()
    for idx, (key, prefix, cls) in enumerate(REGISTRY):
        c = cls(w, idx, subseeds.get(key, 0))
        c.key, c.prefix = key, prefix
        c.setup()
        w.clinics[key] = c
    w.extra_loci = [x for c in w.clinics.values() for x in c.loci_positions()]


def build_all(w):
    """D1's people get mitochondria; then each clinic builds its people from its own streams."""
    r = random.Random(h(w.seed, 814))
    lin = 0
    for p in w.people.values():
        if "mt" in p:
            continue
        mo = w.people.get(p.get("mother") or "")
        if mo is not None and "mt" in mo:
            p["mt"] = child_mt(r, mo)
        else:
            lin += 1
            p["mt"] = {"lin": lin, "v": 0, "h": 0.0, "dec": round(r.uniform(0.1, 0.9), 3) if r.random() < 0.08 else 0.0}
    for c in w.clinics.values():
        c.build()
    w.extra = {k: {"holdout": c.holdout, "validation": c.validation, "state": c.state()} for k, c in w.clinics.items()}


def restore(w):
    """After loading a saved world: give each clinic back its holdout, validation and saved state."""
    for k, c in w.clinics.items():
        e = w.extra.get(k)
        if e:
            c.holdout, c.validation = e["holdout"], e["validation"]
            c.load_state(e.get("state", {}))


def clinic_of(w, p):
    return w.clinics.get(p.get("clinic", "D1"))


def has_disease(w, p) -> bool:
    c = clinic_of(w, p)
    return c.has(p) if c is not None else w.has_d1(p)


__all__ = ["REGISTRY", "Clinic", "make_clinics", "build_all", "restore", "clinic_of", "has_disease"]
