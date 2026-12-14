"""Energy of the 16 nm rhombohedral superlattice tilted together with its nanocubes (SI Figure S18C).

The lattice and its nanocubes are rotated together by theta about an axis
u(psi) = (0, cos psi, sin psi) perpendicular to B (lab x).  The registry of
the energy minimum (a = 20.35 nm, alpha = 73.7 deg, gamma = -13.5 deg) is
kept, so the vdW and steric terms do not change and are not computed here.
The common moment direction m is re-minimised at every (theta, psi) against

    Zeeman       -mu B m_x
    anisotropy   K1 V (m1^2 m2^2 + m2^2 m3^2 + m3^2 m1^2), m_i in the cube frame
    dipolar      over the 26-neighbour shell, or converged over a sphere of
                 radius 24 a (Lorentz sum)

with Ms = 285 kA/m, L = 16 nm and T = 298.15 K.  At theta = 0 the cube
[111] axis lies along B.

The lattice parameters of the minimum and the geometry conventions (basis,
cube orientation, gamma) are those of the rhombohedral superlattice energy
calculation, https://github.com/ZehanMMM/Rhombohedral_Superlattice-Energy_calculation
(free-landscape minimum in outputs/V6.20_energy_landscape_EaAlpha/brush_vdw/R_figure_report.json).

Cases: B = 0.5 and 0.05 T, K1 = -2.0e4 and -1.1e4 J/m3, 26-neighbour and
converged dipole; theta = 0-30 deg in 1.5 deg steps, psi = 30-90 deg.
SI Figure S18C is the 0.5 T, K1 = -2.0e4 J/m3, 26-neighbour curve at
psi = 30 deg, the direction of the observed tilt.

theta_obs is the angle at which g(1, 1.4, 1) of the superlattice lies along
B (13.8 deg at the minimum).  The printed summary gives dE and the moment
tilt from B at theta_obs, psi = 30 deg, for every case.

    python cotilt_landscape.py           # ~6 min, writes outputs/cotilt_landscape.csv
"""
import csv
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, mu_0
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

OUTPUT_DIR = Path(__file__).resolve().parent / "outputs"

L_M = 16.0e-9                                      # nanocube edge
MS_APM = 285_000.0                                 # measured saturation magnetisation
TEMPERATURE_K = 298.15
A_NM = 20.346481898371522                          # free-landscape minimum of the
ALPHA_DEG = 73.71202159356754                      # rhombohedral superlattice
GAMMA_DEG = -13.50099054213851                     # (Ms = 285 kA/m, fitted steric term)

X = np.array([1.0, 0.0, 0.0])                      # field direction (lab)
THETAS = np.arange(0.0, 30.01, 1.5)
PSIS = (30.0, 45.0, 60.0, 75.0, 90.0)
CASES = [(B, K1, lorentz) for B in (0.5, 0.05) for K1 in (-2.0e4, -1.1e4) for lorentz in (False, True)]
N_LORENTZ = 24


# ----------------------------------------------------------------------------- geometry
def basis_unit(alpha_deg):
    """Rows: the three rhombohedral basis vectors (unit length), three-fold axis along x."""
    alpha = np.deg2rad(alpha_deg)
    cp2 = (2.0 * np.cos(alpha) + 1.0) / 3.0
    cp = np.sqrt(max(cp2, 0.0))
    sp = np.sqrt(max(1.0 - cp ** 2, 0.0))
    return np.array([
        [cp, sp, 0.0],
        [cp, -0.5 * sp, (np.sqrt(3.0) / 2.0) * sp],
        [cp, -0.5 * sp, -(np.sqrt(3.0) / 2.0) * sp],
    ])


def basis(a_nm, alpha_deg):
    return basis_unit(alpha_deg) * (float(a_nm) * 1e-9)


Q_SC = basis_unit(90.0).T                          # cube axes for the simple-cubic stacking


def orientation(gamma_deg):
    """Body-to-lab rotation of the cubes; gamma is the twist about the field, gamma = 0 face aligned."""
    g = np.deg2rad((float(gamma_deg) + 60.0) % 120.0 - 60.0)
    cg, sg = np.cos(g), np.sin(g)
    return np.array([[1.0, 0.0, 0.0], [0.0, cg, -sg], [0.0, sg, cg]]) @ Q_SC


def theta_observed(lattice):
    """Angle between the three-fold axis and g(1, 1.4, 1) of the superlattice, deg."""
    recip = np.linalg.inv(lattice).T               # rows b_i
    g = recip.T @ np.array([1.0, 1.4, 1.0])
    threefold = lattice.sum(axis=0)
    c = g @ threefold / np.linalg.norm(g) / np.linalg.norm(threefold)
    return float(np.degrees(np.arccos(c)))


def q_cubic(v):
    x, y, z = v ** 2
    return x * y + y * z + z * x


# ----------------------------------------------------------------------------- energy
class CoTilt:
    def __init__(self):
        self.kT = Boltzmann * TEMPERATURE_K
        self.volume = L_M ** 3
        self.mu = MS_APM * self.volume
        self.dd_coeff = mu_0 / (4.0 * np.pi) * self.mu ** 2
        self.Q0 = orientation(GAMMA_DEG)           # columns: cube axes in the lab frame
        assert abs(abs((self.Q0 @ np.ones(3) / np.sqrt(3)) @ X) - 1.0) < 1e-9   # cube [111] // B
        lattice = basis(A_NM, ALPHA_DEG)
        self.theta_obs = theta_observed(lattice)
        r = np.arange(-1, 2)
        n = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
        n = n[np.any(n != 0, axis=1)]
        n = n[(n @ np.array([9, 3, 1])) > 0]       # the 13 bonds, one of each +/- pair
        self.shell = n @ lattice
        self.d_shell = np.linalg.norm(self.shell, axis=1)
        r = np.arange(-N_LORENTZ, N_LORENTZ + 1)
        n = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
        vol = abs(np.linalg.det(lattice))
        inscribed = N_LORENTZ * min(vol / np.linalg.norm(np.cross(lattice[(i + 1) % 3], lattice[(i + 2) % 3]))
                                    for i in range(3))
        rv = n @ lattice
        d = np.linalg.norm(rv, axis=1)
        keep = (d > 0) & (d < inscribed)
        self.sphere, self.d_sphere = rv[keep], d[keep]

    def dipole(self, R, m, lorentz):
        """Dipolar energy per particle, kBT; m is the common moment direction (lab)."""
        if lorentz:                                # every pair counted twice
            c = ((self.sphere @ R.T) @ m) / self.d_sphere
            return 0.5 * self.dd_coeff * float(np.sum((1 - 3 * c ** 2) / self.d_sphere ** 3)) / self.kT
        c = ((self.shell @ R.T) @ m) / self.d_shell   # 13 bonds = 26 neighbours / 2
        return self.dd_coeff * float(np.sum((1 - 3 * c ** 2) / self.d_shell ** 3)) / self.kT

    def energy(self, R, m, B, K1, lorentz):
        m_cube = (R @ self.Q0).T @ m
        return (-self.mu * B * m[0] + K1 * self.volume * q_cubic(m_cube)) / self.kT + self.dipole(R, m, lorentz)

    def relax_moment(self, R, B, K1, lorentz):
        """Minimum over the moment direction; returns (E in kBT, moment tilt from B in deg)."""
        def f(x):
            th, ph = x
            m = np.array([np.cos(th), np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph)])
            return self.energy(R, m, B, K1, lorentz)
        best = None
        for ph0 in np.linspace(0, 2 * np.pi, 6, endpoint=False):
            res = minimize(f, x0=[0.05, ph0], method="Nelder-Mead",
                           options=dict(xatol=1e-6, fatol=1e-8, maxiter=400))
            if best is None or res.fun < best.fun:
                best = res
        return float(best.fun), float(abs(np.degrees(best.x[0])))


def rotation(theta_deg, psi_deg):
    axis = np.array([0.0, np.cos(np.radians(psi_deg)), np.sin(np.radians(psi_deg))])
    return Rotation.from_rotvec(np.radians(theta_deg) * axis).as_matrix()


def main():
    model = CoTilt()
    print(f"minimum a = {A_NM:.3f} nm, alpha = {ALPHA_DEG:.2f} deg, gamma = {GAMMA_DEG:.2f} deg; "
          f"g(1,1.4,1) // B at theta_obs = {model.theta_obs:.3f} deg")
    rows = []
    for B, K1, lorentz in CASES:
        E0, _ = model.relax_moment(np.eye(3), B, K1, lorentz)
        for psi in PSIS:
            for theta in THETAS:
                E, tilt = model.relax_moment(rotation(theta, psi), B, K1, lorentz) if theta > 0 else (E0, 0.0)
                rows.append(dict(B_T=B, K1_Jpm3=K1, dipole="converged" if lorentz else "26-neighbour",
                                 psi_deg=psi, theta_deg=float(theta), dE_kBT=E - E0, moment_tilt_deg=tilt))
    OUTPUT_DIR.mkdir(exist_ok=True)
    path = OUTPUT_DIR / "cotilt_landscape.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path.name}")

    print(f"\ndE (kBT per particle) at theta_obs = {model.theta_obs:.2f} deg, psi = 30 deg "
          f"(linear interpolation), and the lowest dE over theta > 0, all psi")
    for B, K1, lorentz in CASES:
        dipole = "converged" if lorentz else "26-neighbour"
        case = [r for r in rows if r["B_T"] == B and r["K1_Jpm3"] == K1 and r["dipole"] == dipole]
        line = sorted((r for r in case if r["psi_deg"] == 30.0), key=lambda r: r["theta_deg"])
        t = np.array([r["theta_deg"] for r in line])
        e = np.interp(model.theta_obs, t, [r["dE_kBT"] for r in line])
        tilt = np.interp(model.theta_obs, t, [r["moment_tilt_deg"] for r in line])
        lowest = min((r for r in case if r["theta_deg"] > 0), key=lambda r: r["dE_kBT"])
        print(f"  B {B:4.2f} T, K1 {K1:.1e} J/m3, {dipole:12s}: dE {e:5.2f}, moment {tilt:4.1f} deg from B; "
              f"lowest dE {lowest['dE_kBT']:.3f} at theta {lowest['theta_deg']:.1f}, psi {lowest['psi_deg']:.0f}")


if __name__ == "__main__":
    main()
