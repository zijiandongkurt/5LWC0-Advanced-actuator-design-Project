"""
force_model.py

Analytical lift force model for the Gravity Compensator project.

The implementation follows the equivalent magnetic charge model
described in the project report.

Current implementation:
    - Magnet ring definition
    - Surface magnetic charge densities
    - Axial lift force between two magnet rings
    - Total lift force from multiple stator rings

Not implemented yet:
    - Parasitic radial force
    - Parasitic torque
    - Optimization routines
    - FEM validation
"""

import numpy as np
from scipy.integrate import nquad


from model.parameters import MU0

class MagnetRing:
    """
    Representation of one annular permanent magnet.

    Parameters
    ----------
    rin : float
        Inner radius [m]

    rout : float
        Outer radius [m]

    height : float
        Magnet height [m]

    z_center : float
        Axial centre position [m]

    Br : float
        Remanence [T]

    From the report:
        Each magnet ring is defined by

            rin,i
            rout,i
            hi
            zi
            Br,i
    """

    def __init__(self, rin, rout, height, z_center, Br):

        self.rin = rin
        self.rout = rout
        self.height = height
        self.z_center = z_center
        self.Br = Br

    @property
    def sigma_top(self):
        """
        Surface magnetic charge density on the top face.

        From the report:

            sigma_T = +Br / mu0
        """
        return self.Br / MU0

    @property
    def sigma_bottom(self):
        """
        Surface magnetic charge density on the bottom face.

        From the report:

            sigma_B = -Br / mu0
        """
        return -self.Br / MU0

    @property
    def z_top(self):
        """
        Top face position.

        From the report:

            z_i,T = z_i + h_i/2
        """
        return self.z_center + self.height / 2

    @property
    def z_bottom(self):
        """
        Bottom face position.

        From the report:

            z_i,B = z_i - h_i/2
        """
        return self.z_center - self.height / 2


def _face_to_face_force_z(
        rin1,
        rout1,
        z1,
        sigma1,
        rin2,
        rout2,
        z2,
        sigma2,
):
    """
    Axial force contribution between two charged annular faces.

    From the report:

        dF =
        mu0*sigma1*sigma2/(4*pi)
        *
        R/|R|^3
        *
        dA1*dA2

    For the lift force, only the z-component is used:

        dFz =
        mu0*sigma1*sigma2/(4*pi)
        *
        (z2-z1)/|R|^3
        *
        dA1*dA2

    Cylindrical area element:

        dA = r dr dtheta

    Distance magnitude:

        |R|^2 =
        r1^2
        + r2^2
        - 2*r1*r2*cos(theta2-theta1)
        + (z2-z1)^2
    """

    coefficient = MU0 * sigma1 * sigma2 / (4 * np.pi)

    def integrand(r2, theta2, r1, theta1):

        distance_sq = (
                r1 ** 2
                + r2 ** 2
                - 2 * r1 * r2 * np.cos(theta2 - theta1)
                + (z2 - z1) ** 2
        )

        distance = np.sqrt(distance_sq)

        return (
                coefficient
                * (z2 - z1)
                / distance ** 3
                * r1
                * r2
        )

    result, error = nquad(
        integrand,
        [
            [rin2, rout2],
            [0, 2 * np.pi],
            [rin1, rout1],
            [0, 2 * np.pi],
        ],
    )

    return result


def compute_lift_force_between_rings(rotor, stator):
    """
    Total lift force between one rotor ring and one stator ring.

    From the report:

        Fz,R<->S

        =
        Fz(RT,ST)
        +
        Fz(RT,SB)
        +
        Fz(RB,ST)
        +
        Fz(RB,SB)

    where:

        RT = rotor top face
        RB = rotor bottom face

        ST = stator top face
        SB = stator bottom face
    """

    force = 0.0

    face_pairs = [

        # Rotor top ↔ Stator top
        (
            rotor.z_top,
            rotor.sigma_top,
            stator.z_top,
            stator.sigma_top,
        ),

        # Rotor top ↔ Stator bottom
        (
            rotor.z_top,
            rotor.sigma_top,
            stator.z_bottom,
            stator.sigma_bottom,
        ),

        # Rotor bottom ↔ Stator top
        (
            rotor.z_bottom,
            rotor.sigma_bottom,
            stator.z_top,
            stator.sigma_top,
        ),

        # Rotor bottom ↔ Stator bottom
        (
            rotor.z_bottom,
            rotor.sigma_bottom,
            stator.z_bottom,
            stator.sigma_bottom,
        ),
    ]

    for z1, sigma1, z2, sigma2 in face_pairs:

        force += _face_to_face_force_z(
            rotor.rin,
            rotor.rout,
            z1,
            sigma1,
            stator.rin,
            stator.rout,
            z2,
            sigma2,
        )

    return force


def compute_total_lift_force(rotor, stator_rings):
    """
    Total lift force from all stator rings.

    From the report:

        Fz,total

        =
        Fz,R<->B1
        +
        Fz,R<->B2
        +
        Fz,R<->M

    Parameters
    ----------
    rotor : MagnetRing

    stator_rings : list[MagnetRing]

    Returns
    -------
    float
        Total lift force [N]
    """

    total_force = 0.0

    for stator in stator_rings:
        total_force += compute_lift_force_between_rings(
            rotor,
            stator
        )

    return total_force