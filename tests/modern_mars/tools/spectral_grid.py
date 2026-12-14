"""Spectral quadrature within the editable 1 nm Mars solar photon bins."""
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

import numpy as np

REF = Path(__file__).resolve().parents[1] / "reference"
CENTERS = np.arange(120.5, 800.0)
LINE_CENTER = 121.567
SOLAR_PROFILE = "solar_lya_gunar_2008"


@lru_cache(None)
def spectrum(name):
    x, y = np.loadtxt(REF / "subgrid" / (name + ".dat"), unpack=True)
    if not np.all(np.diff(x) > 0) or not np.all(np.isfinite(y)) or np.any(y < 0):
        raise ValueError(f"Invalid optical reference {name}")
    return x, y


class SpectralGrid(NamedTuple):
    parent: np.ndarray    # zero-based index into the 680 editable bins
    wave: np.ndarray      # midpoint nm
    width: np.ndarray     # geometric nm
    weight: np.ndarray    # fraction of this parent's incident photons


def spectral_grid(uv_step=.0025, short_step=.005, line_step=.0005, sr_subdivisions=2):
    # Split the separate coverage domains exactly at their data/branch edges.
    sr_start, sr_end = 1.e7 / 57000., 1.e7 / 49000.5
    edges = [120.]
    for left, right, step in [(120, 121, short_step), (121, 122, line_step),
                              (122, 130, short_step), (130, 175, 1.),
                              (175, 205, uv_step), (205, 800, 1.)]:
        per_bin = round(1. / step)
        if per_bin < 1 or not np.isclose(per_bin * step, 1., rtol=0., atol=1e-12):
            raise ValueError("Each spectral step must divide 1 nm")
        edges.extend(np.linspace(left, right, (right-left)*per_bin+1)[1:])
    offset, intensity = spectrum(SOLAR_PROFILE)
    line_wave = LINE_CENTER + .1 * offset
    # Retain every native 0.5 cm-1 SR knot and subdivide the measured intervals
    # to resolve transmission between line centers and wings.
    if sr_subdivisions < 1 or int(sr_subdivisions) != sr_subdivisions:
        raise ValueError("SR subdivisions must be a positive integer")
    wn = np.linspace(49000.5, 57000., 15999*int(sr_subdivisions)+1)
    edges = np.unique(np.round(np.r_[edges, 1.e7/wn, line_wave, 121.4, 121.9,
                                      sr_start, sr_end, 196.4], 11))
    wave = (edges[:-1] + edges[1:]) / 2
    width = np.diff(edges)
    parent = np.floor(wave).astype(int) - 120
    weight = width.copy()
    # Table A.1 is spectral energy intensity per wavelength. Convert to relative
    # photon density by multiplying by wavelength. Within the measured window
    # the endpoints supply a linear continuum estimate, removed from the line.
    photon_shape = line_wave * intensity
    baseline = np.interp(line_wave, line_wave[[0,-1]], photon_shape[[0,-1]])
    line_shape = np.maximum(photon_shape - baseline, 0.)
    within = parent == 1
    weight[within] = width[within] * np.interp(wave[within], line_wave, line_shape, left=0., right=0.)
    weight[within] /= weight[within].sum()
    return SpectralGrid(parent, wave, width, weight)


def incident_weights(grid, flux):
    """Distribute editable integrated photon flux, preserving an empty bin too."""
    weight = grid.weight.copy()
    within = grid.parent == 1
    # Neighboring 1 nm bins estimate background per nm at 121.5 nm. Treat any
    # excess as line photons. Both contributions integrate to the supplied total.
    total = flux[1]
    background = min(total, .5 * (flux[0] + flux[2]))
    continuum_fraction = background / total if total > 0 else 1.
    weight[within] = (1.-continuum_fraction)*weight[within] + continuum_fraction*grid.width[within]
    if np.any(weight < 0) or not np.allclose(np.bincount(grid.parent, weight), 1., rtol=0., atol=4e-13):
        raise ValueError("Spectral quadrature does not conserve photons per main bin")
    return weight


def at(name, wave):
    x, y = spectrum(name)
    if wave.size and (wave.min() < x[0] or wave.max() > x[-1]):
        raise ValueError(f"Out of measured coverage for {name}")
    return np.interp(wave, x, y)


def temperature_mix(cold, warm, t, t0, t1):
    f = np.clip((t - t0)/(t1 - t0), 0., 1.)
    return cold + f * (warm - cold)


class RefinedOptics:
    """Precompute the fixed spectral shapes, reusing them across temperature layers."""
    def __init__(self, grid):
        self.grid = grid
        x, parent = grid.wave, grid.parent
        self.fuv = x < 130.
        self.line = parent == 1
        self.core = (x >= 121.4) & (x < 121.9)
        self.uv = (x >= 175.) & (x < 205.)
        self.o2_lu = at("o2_lu_303k", x[self.fuv])
        self.o2_core = {t: at(f"o2_lewis_{t}k", x[self.core]) for t in [84,203,288]}
        # Table II has overlapping scans at two wavelengths, and two measured
        # yields of 1.01. Average repeats and constrain physical probabilities.
        raw_w, raw_q = np.loadtxt(REF/"subgrid/o2_lacoursiere_o1d.dat", unpack=True)
        yw, group, count = np.unique(raw_w,return_inverse=True,return_counts=True)
        q = np.clip(np.bincount(group,raw_q)/count, 0., 1.)
        # Join the measured window to the case's surrounding unit O(1D) yield.
        self.o2_excited_yield = np.interp(x[self.fuv], np.r_[121.,yw,122.],np.r_[1.,q,1.])
        self.water_core = at("h2o_lewis_235k", x[self.core])
        self.co2_line = [at(f"co2_yoshino_{t}k", x[self.line]) for t in (195,295)]
        self.co2_uv = [self._co2_shape(t) for t in (195,295)]
        # Above the last complete 295 K bin both endpoint spectra come from
        # Broussard et al.; their published warm endpoint is 300 K.
        self.co2_upper_t = np.where(x[self.uv] < np.floor(spectrum("co2_parkinson_295k")[0][-1]), 295., 300.)
        # The measured SR fit begins inside the 175--176 bin, at 175.4386 nm.
        self.sr = (x >= 1.e7/57000.) & (x <= 1.e7/49000.5)
        self.coeff = {}
        for name in ["130-190", "190-280", "280-500"]:
            data = np.loadtxt(REF / (name + ".cf4"), skiprows=3)
            self.coeff[name] = [np.interp(1.e7/x[self.sr], data[:,0], data[:,i]) for i in (1,2,3)]
        # Use a single continuum component. Join the legacy positive wing at
        # 193 nm to the first continuum-only Coquart point at 196.40 nm.
        self.continuum = np.zeros_like(x)
        legacy193 = 1.e-24 * np.polynomial.polynomial.polyval(
            193., [-23837.947,419.73085,-2.7640139,.0080723193,-8.8255447e-6])
        wave_c, sig_c = spectrum("o2_coquart_219k")
        supported = (x >= 193.) & (x < 205.)
        self.continuum[supported] = np.interp(x[supported], np.r_[193.,wave_c], np.r_[legacy193,sig_c])
        self.lu_sr_edge = at("o2_lu_303k_edge", x[(x >= 175.) & ~self.sr & (x < 176.)])
        self.sr_edge = (x >= 175.) & ~self.sr & (x < 176.)
        oh = np.loadtxt(REF / "OH.dat", skiprows=2)
        self.oh_line = np.interp(x[self.line], .1*oh[:,0], oh[:,3])

    def _co2_shape(self, temperature):
        grid = self.grid
        w = grid.wave[self.uv]
        p = grid.parent[self.uv]
        x, measured = spectrum(f"co2_parkinson_{temperature}k")
        # Complete bins use measured structure, with their original corrected
        # absorption means. Thus extinction in the published shape never adds
        # its full Rayleigh contribution to the case's mean photodissociation.
        limit = np.floor(x[-1])
        use = w < limit
        coarse = np.loadtxt(REF/"CO2.dat", skiprows=4)
        old = np.interp(CENTERS, coarse[:,0], coarse[:,1 if temperature==195 else 2], left=0.,right=0.)
        values = np.empty_like(w)
        values[use] = np.interp(w[use], x, measured)
        weights = grid.width[self.uv][use]
        # Subtract the positive smooth excess first. Rescale the remaining
        # within-bin structure to the absorption-only reference.
        sums = np.bincount(p[use], weights * values[use], minlength=len(CENTERS))
        values[use] = np.maximum(0., values[use] - np.maximum(0., sums[p[use]]-old[p[use]]))
        corrected = np.bincount(p[use], weights*values[use], minlength=len(CENTERS))
        if np.any(corrected[p[use]] <= 0):
            raise ValueError("Empty high-resolution CO2 shape")
        values[use] *= old[p[use]] / corrected[p[use]]
        # Temperature interpolation uses 300 K wherever both tails are active.
        tail = "co2_broussard_195k" if temperature==195 else "co2_broussard_300k"
        values[~use] = at(tail,w[~use])
        return values

    def apply(self, absorption, effective, temperature):
        p = self.grid.parent
        # Coarse-only absorbers keep their within-bin means.
        a = {name: values[p].copy() for name,values in absorption.items()}
        e = {name: values[p].copy() for name,values in effective.items()}
        a["CO2"][self.line] = temperature_mix(*self.co2_line, temperature, 195.,295.)
        a["CO2"][self.uv] = temperature_mix(*self.co2_uv, temperature,195.,self.co2_upper_t)
        e["CO2_excited"][self.line] = a["CO2"][self.line]
        e["CO2_ground"][self.uv] = a["CO2"][self.uv]
        o2 = a["O2"]
        o2[self.fuv] = self.o2_lu
        t0,t1 = (84,203) if temperature <= 203. else (203,288)
        o2[self.core] = temperature_mix(self.o2_core[t0],self.o2_core[t1],temperature,t0,t1)
        # Both O2 channels use the same measured total absorption.
        excited = self.o2_excited_yield
        e["O2_excited"][self.fuv] = o2[self.fuv]*excited
        e["O2_ground"][self.fuv] = o2[self.fuv]*(1.-excited)
        t = np.clip(temperature,130.,500.)
        name = "130-190" if t<190. else "190-280" if t<280. else "280-500"
        a0,a1,a2 = self.coeff[name]
        theta = ((t-100.)/10.)**2
        # The fitting tables can give negative line-wing residuals. Set the
        # SR component floor before adding the independently measured continuum.
        o2[self.uv] = self.continuum[self.uv]
        o2[self.sr] += 1.e-20*np.maximum(0.,(a0*theta+a1)*theta+a2)
        o2[self.sr_edge] = self.lu_sr_edge
        e["O2_ground"][self.uv] = o2[self.uv]
        a["H2O"][self.core] = self.water_core
        for channel,yield_ in (("H2O_ground",.78),("H2O_excited",.11),("H2O_two_H_O",.11)):
            e[channel][self.line] = yield_*a["H2O"][self.line]
        e["OH_excited"][self.line] = self.oh_line
        a["OH"][self.line] = e["OH_ground"][self.line]+self.oh_line
        return a, e

