"""Reduced (1D) drying model of a suspension drop: shell at a critical solids
fraction, filtration, receding front; Monte Carlo over uncertain inputs;
calibration against 3D demInterFoam runs.  See ../README.md."""
from .model import run, DEFAULTS, merged
