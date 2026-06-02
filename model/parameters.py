"""
parameters.py

Baseline parameters for the Gravity Compensator force model.
All values are in SI units.
"""

import numpy as np

MU0 = 4 * np.pi * 1e-7

# Global geometry bounds from the project requirement
R_MIN = 0.025      # [m]
R_MAX = 0.070      # [m]
Z_MAX = 0.050      # [m]

# Baseline magnet material
BR_N35 = 1.20      # [T]

# Baseline magnet ring geometry
RIN_BASE = 0.025   # [m]
ROUT_BASE = 0.070  # [m]
H_BASE = 0.010     # [m]

# Baseline air gap
GAP_BASE = 0.010   # [m]

# Requirement targets
TARGET_LIFT_FORCE = 50.0       # [N]
MAX_PARASITIC_FORCE = 5.0      # [N]
MAX_PARASITIC_TORQUE = 0.1     # [Nm]