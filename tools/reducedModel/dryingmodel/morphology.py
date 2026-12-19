"""Morphology label of one dried grain.

Order of precedence (a grain gets the first label that applies):
  1. "blown"    the wet front boils inside a hollow or dense grain while
                vapour must still cross the crust: inflation, blow holes or
                rupture risk (Handscomb and Kraft 2010).
  2. "buckled"  a hollow grain whose shell at lock is thinner than the
                buckling-onset ratio h/R_lock < chi_buckle (Tsapis et al.
                2005: T/R_B = 0.28 +- 0.14 for 1 um particles, 0.09 for 85 nm).
  3. "hollow"   rigid hollow shell, hollow volume fraction >= hollow_min.
  4. "dense"    compact grain (hollow volume fraction < hollow_min).
"""
LABELS = ("dense", "hollow", "buckled", "blown")


def classify(out, P):
    hollow = out["hollow_fraction"] >= P["hollow_min"]
    if out["boiling"]:
        return "blown"
    if hollow and out["hOverR_lock"] < P["chi_buckle"]:
        return "buckled"
    return "hollow" if hollow else "dense"
