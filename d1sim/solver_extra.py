"""Shared helpers for the clinics' reference-solver steps."""
from __future__ import annotations

import csv


def _rows(path):
    return list(csv.DictReader(open(path)))


def load_clinic(s, folder):
    coh = {r["person_id"]: r for r in _rows(s.run / folder / "cohort.csv")}
    for r in coh.values():
        r["age"], r["severity"] = int(r["age"]), int(r["severity"])
    ho = {r["person_id"]: r for r in _rows(s.run / folder / "holdout.csv")}
    va = {r["person_id"]: r for r in _rows(s.run / folder / "validation.csv")}
    for r in list(ho.values()) + list(va.values()):
        r["age"] = int(r["age"])
    return coh, ho, va
