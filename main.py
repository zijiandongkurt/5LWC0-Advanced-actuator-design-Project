from model.force_model import MagnetRing, compute_lift_force_between_rings
from model.parameters import RIN_BASE, ROUT_BASE, H_BASE, BR_N35, GAP_BASE


def run_single_case():
    rotor_center = 0.010

    rotor = MagnetRing(
        rin=RIN_BASE,
        rout=ROUT_BASE,
        height=H_BASE,
        z_center=rotor_center,
        Br=BR_N35,
    )

    bottom_center = rotor.z_bottom - GAP_BASE - H_BASE / 2

    bottom = MagnetRing(
        rin=RIN_BASE,
        rout=ROUT_BASE,
        height=H_BASE,
        z_center=bottom_center,
        Br=BR_N35,
    )

    Fz = compute_lift_force_between_rings(rotor, bottom)

    print(f"Gap = {GAP_BASE * 1000:.1f} mm")
    print(f"Lift force = {Fz:.3f} N")


if __name__ == "__main__":
    run_single_case()