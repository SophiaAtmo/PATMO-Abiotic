"""Temperature-dependent Mars cross sections and transfer within 1 nm solar bins.

Data and formulas are identified in reference/manifest.json and the case README.
The case README distinguishes measured spectra, evaluated weak absorption tails,
and gaps in coverage. Total and branch cross sections are stored separately.
"""
from functools import lru_cache
from pathlib import Path
import numpy as np
from spectral_grid import CENTERS, RefinedOptics, incident_weights, spectral_grid

REF = Path(__file__).resolve().parents[1]/"reference"


@lru_cache(None)
def table(name, skip):
    a = np.loadtxt(REF/name, skiprows=skip, delimiter="," if name.endswith(".csv") else None)
    return a


def sample(name, skip, wavelength, column=1):
    a = table(name, skip)
    return np.interp(wavelength, a[:, 0], a[:, column], left=0., right=0.)


def bin_average(x, y, left, right, *, cutoff_nm=np.inf):
    """Integrate the linear table up to the threshold, dividing by full bin width."""
    order = np.argsort(x)
    x, y = x[order], y[order]
    result = []
    for lo, hi in zip(left, right):
        lo1, hi1 = max(lo, x[0]), min(hi, x[-1], cutoff_nm)
        if hi1 <= lo1:
            result.append(0.)
            continue
        xx = np.r_[lo1, x[(x > lo1) & (x < hi1)], hi1]
        yy = np.interp(xx, x, y)
        result.append(np.sum(np.diff(xx)*(yy[1:]+yy[:-1])*.5)/(hi-lo))
    return np.array(result)


@lru_cache(None)
def ozone_visible():
    a = table("O3Chap.dat", 3)
    lo = np.arange(120., 800.)
    return bin_average(1e7/a[:, 0], a[:, 1], lo, lo+1)


def o2_dissociating_fraction(centers):
    # Uniform absorption and photon flux within each 1 nm bin. JPL threshold, 242.3 nm.
    return np.clip(242.3 - (centers - 0.5), 0., 1.)


@lru_cache(None)
def oh_branches():
    # PATMO's SwRI table gives wavelength in angstroms and both partial cross sections in cm2.
    # Integrate each allowed channel before averaging, excluding the raw long-wave tails.
    data = table("OH.dat", 2)
    wavelength = data[:, 0] * 0.1
    edges = np.arange(120., 801.)
    ground = bin_average(wavelength, data[:, 2], edges[:-1], edges[1:], cutoff_nm=279.)
    excited = bin_average(wavelength, data[:, 3], edges[:-1], edges[1:], cutoff_nm=194.)
    return ground, excited


def ozone_yield(lam, temperature):
    t = np.clip(temperature, 200., 320.)
    q1 = np.exp(-825.518/(.695*t))
    long = (.8036/(1+q1)*np.exp(-((304.225-lam)/5.576)**4)
            +q1/(1+q1)*8.9061*(t/300)**2*np.exp(-((314.957-lam)/6.601)**2)
            +.1192*(t/300)**1.5*np.exp(-((310.737-lam)/2.187)**2)+.0765)
    return np.select([lam<193, lam<225, lam<306, lam<328, lam<340],
                     [.0137*193-2.16, .0137*lam-2.16, .9, long, .08], 0.)


def _main_bin_tables(lam, temperature):
    if not np.array_equal(lam, np.arange(120.5, 800., 1.)):
        raise ValueError("Reference photolysis currently requires 120.5..799.5 nm in 1 nm bins")
    t = float(temperature)
    fraction = (np.clip(t, 195., 295.)-195.)/100.
    co2 = (1-fraction)*sample("CO2.dat", 4, lam, 1)+fraction*sample("CO2.dat", 4, lam, 2)
    o2 = sample("O2.dat", 3, lam)
    o3 = sample("O3.dat", 3, lam)
    # The Chappuis table begins at 400 nm; no overlapping bands are added twice.
    o3 += ozone_visible()
    h2o = sample("h2oavgtbl.dat", 4, lam)
    h2o2 = sample("H2O2.dat", 3, lam)*1e4  # published input table is m2
    mask = (lam >= 260.5) & (lam <= 349.5)
    x = lam[mask]
    aa = [64761.,-921.70972,4.535649,-.0044589016,-.00004035101,1.6878206e-7,-2.652014e-10,1.5534675e-13]
    bb = [6812.3,-51.351,.11522,-.000030493,-1.0924e-7]
    f = 1/(1+np.exp(-1265/np.clip(t, 200., 400.)))
    h2o2[mask] = 1e-21*(f*np.polynomial.polynomial.polyval(x, aa)+(1-f)*np.polynomial.polynomial.polyval(x, bb))
    ho2 = np.zeros_like(lam)
    mask = (lam >= 190.) & (lam <= 250.)
    v = 1e7/lam[mask]
    ho2[mask] = 1.64e-18/(1-30612/v)*np.exp(-4.91*np.log((v-30612)/(50260-30612))**2)
    oh0, oh1 = oh_branches()
    absorption = {"CO2":co2,"O2":o2,"O3":o3,"H2O":h2o,"H2O2":h2o2,"HO2":ho2,"OH":oh0+oh1}
    for s, xs in absorption.items():
        if not np.all(np.isfinite(xs)) or np.min(xs) < -1e-30:
            raise ValueError(f"Invalid {s} cross section at {t} K")
        absorption[s] = np.maximum(xs, 0.)
    y = ozone_yield(lam, t)
    if np.any((y < 0) | (y > 1)):
        raise ValueError("O3 yield outside [0,1]")
    # The 121-122 nm bin contains Lyman-alpha (121.567 nm). The measured
    # 0.11 three-fragment yield is taken from the H+OH branch only in this bin.
    water_three_fragment = np.where(lam == 121.5, .11, 0.)
    water_excited = np.where(lam < 145., .11, 0.)
    effective = {
        "CO2_ground":co2*(lam>167), "CO2_excited":co2*(lam<167),
        "O2_ground":o2*(lam>175)*o2_dissociating_fraction(lam), "O2_excited":o2*(lam<175),
        "O3_ground":o3*(1-y), "O3_excited":o3*y,
        "OH_ground":oh0, "OH_excited":oh1, "HO2_ground":ho2,
        "H2O_ground":h2o*(1. - water_excited - water_three_fragment),
        "H2O_excited":h2o*water_excited,
        "H2O_two_H_O":h2o*water_three_fragment,
        "H2O2_ground":h2o2*np.where(lam<230, .85, 1.),
        "H2O2_minor":h2o2*np.where(lam<230, .15, 0.),
    }
    return absorption, effective


@lru_cache(None)
def default_optics():
    return RefinedOptics(spectral_grid())


def fine_cross_sections(temperature, optics):
    return optics.apply(*_main_bin_tables(CENTERS, temperature), temperature)


def cross_sections(lam, temperature):
    """Unattenuated width means for diagnostics. Transfer uses fine_cross_sections."""
    if not np.array_equal(lam, CENTERS):
        raise ValueError("Expected the 680 main wavelength centers")
    optics = default_optics()
    grid = optics.grid
    return tuple({k: np.bincount(grid.parent, grid.width*v) for k,v in group.items()}
                 for group in fine_cross_sections(temperature, optics))


def write_optics(path, solar, temperatures, species, channels):
    optics = default_optics()
    grid = optics.grid
    weights = incident_weights(grid, solar[:,1])
    unique_t, level = np.unique(temperatures, return_inverse=True)
    keys = [r[5] for r in channels]
    # No zero-filled species or repeated temperatures in the stored optics.
    parents = list(dict.fromkeys(r[1] for r in channels))
    with path.open("wb") as f:
        # Version 2 identifies sub-bin quadrature and its binary layout.
        np.array([2,len(CENTERS),len(grid.wave),len(channels),len(temperatures),
                  len(parents),len(unique_t)], dtype="<i4").tofile(f)
        for indices in [grid.parent,level,[species.index(p) for p in parents]]:
            (np.asarray(indices,dtype="<i4")+1).tofile(f)
        weights.astype("<f8").tofile(f)
        for t in unique_t:
            aa, pp = fine_cross_sections(t,optics)
            if set(parents)!=set(aa) or set(keys)!=set(pp):
                raise ValueError("Network channels do not match the supplied optics")
            for parent in parents:
                partials=[pp[r[5]] for r in channels if r[1]==parent and r[5].startswith(parent+"_")]
                target=aa[parent].copy()
                if parent=="O2":
                    target*=o2_dissociating_fraction(CENTERS[grid.parent])
                if (not partials or not np.all(np.isfinite(partials)) or np.min(partials)<0 or
                        not np.allclose(np.sum(partials,axis=0),target,rtol=1e-12,atol=0.)):
                    raise ValueError(f"Invalid or unbalanced sub-bin cross sections for {parent} at {t} K")
            np.asarray([aa[p] for p in parents],dtype="<f8").tofile(f)
            np.asarray([pp[k] for k in keys],dtype="<f8").tofile(f)
    return {"temperature_min_K":float(min(temperatures)), "temperature_max_K":float(max(temperatures)),
            "co2_endpoint_held_layers":int(np.sum(np.array(temperatures)<195)),
            "photo_channels":len(channels),"wavelength_bins":len(CENTERS),"transfer_points":len(grid.wave),
            "temperature_tables":len(unique_t),"binary_version":2}
