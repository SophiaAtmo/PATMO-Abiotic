"""Validate editable Mars workbooks and invoke the existing PATMO generators.

Source overlays come from this case. Generated files go to the selected build
directory; the shared generator and its Fortran templates are read-only.
"""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile

import numpy as np
from openpyxl import load_workbook
from photolysis import write_optics
from export_xsecs import read_optics, sha256 as sha, write_review

CASE = Path(__file__).resolve().parents[1]
ROOT = CASE.parents[1]
AMU_G = 1.66053906660e-24
PROFILE_FIELDS = ["index", "alt", "dummy", "Kzz", "Tgas"]
SECONDS_PER_YEAR = 365.25 * 86400


def fail(message):
    raise ValueError(message)


def rows(book, sheet):
    wb = load_workbook(CASE/book, read_only=True, data_only=True)
    if sheet not in wb.sheetnames:
        fail(f"{book}: missing sheet {sheet}")
    data = list(wb[sheet].values)
    wb.close()
    return [list(r) for r in data if any(v is not None for v in r)]


def f90(value):
    return f"{float(value):.16e}".replace("e", "d")


def validate_reaction(reactants, products, atoms, label):
    for s in reactants+products:
        if s not in atoms:
            fail(f"{label}: unknown species {s}; M must not be an independent species")
    before = sum((np.array(atoms[s]) for s in reactants), np.zeros(5, dtype=int))
    after = sum((np.array(atoms[s]) for s in products), np.zeros(5, dtype=int))
    if not np.array_equal(before, after):
        fail(f"{label}: elemental imbalance {before-after}")


def validate_inputs():
    spec = json.loads((CASE/"tools/species.json").read_text())
    species, atoms = spec["species"], spec["atoms"]
    settings = rows("settings.xlsx", "Settings")
    if settings[0][:3] != ["Parameter", "unit", "input"]:
        fail("Settings header must begin Parameter, unit, input")
    cfg = {}
    for r in settings[1:]:
        if r[0] in cfg or r[2] is None:
            fail(f"Missing/duplicate setting: {r[0]}")
        if r[0] == "endTime_s":
            fail("Use endTime_yr in Earth years. A v1 duration in seconds must first be divided by 31557600.")
        if r[0] == "endTime_yr" and r[1] != "Earth yr":
            fail("endTime_yr must be in Earth yr (365.25 days)")
        cfg[r[0]] = r[2]
    expected = {"cellsNumber", "cellThickness", "photoBinsNumber", "wavelengMin", "wavelengMax", "zenith_angle", "TOA_para",
                "surfacePressure_Pa", "surfaceGravity", "planetRadius", "waterMode", "fixedLowerSpecies", "deposition_O3", "deposition_H2O2",
                "hydrogenEscape", "molecularDiffusion", "thermalAlpha_H", "rtol", "atol", "initialStep_s", "maxPhotoStep_s", "endTime_yr", "outputInterval_s", "steadyFractionPerSol"}
    if set(cfg) != expected:
        fail(f"Unknown/missing settings: {set(cfg)^expected}")
    fixed = {"waterMode":"fixed_profile", "fixedLowerSpecies":"CO2,N2,Ar", "hydrogenEscape":"diffusion_limited", "molecularDiffusion":"chaffin_CO2"}
    for key, value in fixed.items():
        if cfg[key] != value:
            fail(f"This case currently implements {key}={value}, received {cfg[key]}")
    for key in expected-set(fixed):
        value = float(cfg[key])
        if not math.isfinite(value):
            fail(f"Non-finite setting {key}")
        cfg[key] = value
        if key != "thermalAlpha_H" and value < 0:
            fail(f"Negative setting {key}")
    for key in ("cellsNumber", "cellThickness", "photoBinsNumber"):
        if cfg[key] != int(cfg[key]) or cfg[key] <= 0:
            fail(f"{key} must be a positive integer")
        cfg[key] = int(cfg[key])
    if cfg["cellsNumber"] < 3 or not 0 <= cfg["zenith_angle"] < 90 or not 0 <= cfg["TOA_para"] <= 1:
        fail("Invalid grid or radiation geometry")
    if not (cfg["surfaceGravity"]>0 and cfg["planetRadius"]>0 and cfg["surfacePressure_Pa"]>0):
        fail("Gravity, radius and reference surface pressure must be positive")
    duration = cfg["endTime_yr"] * SECONDS_PER_YEAR
    if not (math.isfinite(duration) and cfg["rtol"]>0 and cfg["atol"]>0 and
            0<cfg["initialStep_s"]<=cfg["maxPhotoStep_s"]<=duration and cfg["outputInterval_s"]>0):
        fail("Invalid solver tolerance or time settings")
    if (cfg["wavelengMin"],cfg["wavelengMax"],cfg["photoBinsNumber"]) != (120,800,680):
        fail("Packaged cross sections require 120..800 nm edges, 680 bins; revise photolysis.py to change this")
    profile = rows("profile.xlsx", "Profile")
    names = profile[0][5:]
    if profile[0][:5] != PROFILE_FIELDS or len(names) != len(species) or set(names) != set(species):
        fail("Profile requires index, alt, dummy, Kzz, Tgas and each Mars species exactly once")
    # Retain the user's column order. PATMO's reaction order can differ.
    spec["species"] = species = names
    data = np.asarray(profile[1:], dtype=float)
    if data.shape != (cfg["cellsNumber"],len(profile[0])) or not np.all(np.isfinite(data)):
        fail("Profile shape or numeric values invalid")
    if not np.array_equal(data[:,0],np.arange(1,len(data)+1)):
        fail("Profile layer indices must be 1..cellsNumber")
    centers = (np.arange(len(data))+.5)*cfg["cellThickness"]/1000
    if not np.allclose(data[:,1],centers,rtol=0,atol=1e-9):
        fail("Profile altitude must give uniform layer centers, beginning at half a cell")
    if np.any(data[:,2]!=0):
        fail("dummy must be zero; species-dependent diffusion is computed at runtime")
    if np.any(data[:,3] < 0) or np.any(data[:,4] <= 110) or np.any(data[:,5:] < 0) or np.any(data[:,5:].sum(axis=1)<=0):
        fail("Invalid Kzz, temperature (must exceed 110 K), or density")
    atom_masses=np.array([spec["atomic_mass_u"][a] for a in spec["elements"]])*AMU_G
    molecular_masses=np.array([np.dot(atoms[s],atom_masses) for s in species])
    n0=data[0,5:].sum()
    mean0=np.dot(data[0,5:],molecular_masses)/n0
    # A half-cell hydrostatic extrapolation is only a consistency check; the
    # workbook profile, not this estimate, supplies actual runtime densities.
    p0_est=n0*1.380649e-16*data[0,4]/10*np.exp(mean0*cfg["surfaceGravity"]*data[0,1]*1e5/(1.380649e-16*data[0,4]))
    if abs(p0_est/cfg["surfacePressure_Pa"]-1)>0.01:
        fail(f"Profile implies approximately {p0_est:.3f} Pa at z=0, inconsistent with surfacePressure_Pa; update both inputs")
    thermal = rows("reaction_network.xlsx", "Thermal")
    if thermal[0][:8] != ["@format:idx","R","R","R","P","P","P","k"]:
        fail("Thermal header must begin @format:idx,R,R,R,P,P,P,k")
    thermal = thermal[1:]
    hashes = set()
    for i, row in enumerate(thermal,1):
        if row[0] != i or not isinstance(row[7],str):
            fail(f"Invalid thermal row {i}")
        reactants, products = [s for s in row[1:4] if s], [s for s in row[4:7] if s]
        if not reactants or not products:
            fail(f"Empty reaction side in thermal row {i}")
        validate_reaction(reactants,products,atoms,f"Thermal {i}")
        signature = (tuple(sorted(reactants)),tuple(sorted(products)))
        if signature in hashes:
            fail(f"Duplicate thermal reaction {i}; combine contributions in one coefficient")
        hashes.add(signature)
        if not re.fullmatch(r"[A-Za-z0-9_().,+*/\- ]+",row[7]):
            fail(f"Unsupported characters in rate expression {i}")
    photo = rows("reaction_network.xlsx", "Photolysis")
    if photo[0][:6] != ["idx","Reactant","P1","P2","P3","Channel key"]:
        fail("Invalid Photolysis header")
    photo = photo[1:]
    if len({r[5] for r in photo}) != len(photo):
        fail("Duplicate photolysis channel key")
    for i, r in enumerate(photo,1):
        if r[0] != i:
            fail("Photo indices must be sequential")
        validate_reaction([r[1]],[s for s in r[2:5] if s],atoms,f"Photo {i}")
    solar = rows("solar_flux.xlsx", "Solar")
    if solar[0] != ["Wavelength (nm)", "Irradiance photon/(cm2 s nm)"]:
        fail("Solar header/units changed")
    solar = np.asarray(solar[1:],dtype=float)
    if solar.shape != (680,2) or not np.array_equal(solar[:,0],np.arange(120.5,800.,1.)):
        fail("Solar spectrum must have exactly 680 ascending 1 nm bin centers")
    if not np.all(np.isfinite(solar)) or np.any(solar[:,1]<0):
        fail("Invalid solar photon flux")
    for record in json.loads((CASE/"reference/manifest.json").read_text())["files"]:
        if sha(CASE/"reference"/record["file"]) != record["sha256"]:
            fail(f"Reference data changed: {record['file']}; update provenance explicitly")
    return spec,cfg,data,thermal,photo,solar


def write_inputs(spec,cfg,profile,thermal,photo,solar,folder):
    """Keep workbook exports separate from the source tree and any running model."""
    folder.mkdir(parents=True, exist_ok=True)
    lines = ["#@var:T=Tgas", "@format:idx,R,R,R,P,P,P,rate", "@ghost:Ar"]
    lines += [",".join(str(x or "") for x in r[:7])+","+r[7].replace(",",";") for r in thermal]
    (folder/"reaction_network.ntw").write_text("\n".join(lines)+"\n")
    lines = ["network = reaction_network.ntw"]
    lines += [f"{key} = {cfg[key]}" for key in ("cellsNumber","cellThickness","photoBinsNumber","wavelengMin","wavelengMax","zenith_angle","TOA_para")]
    lines += ["usePhotochemistry = T","useHescape = F","useWaterRemoval = F","useAerosolformation = F","plotRates = F",
              "# H escape and boundaries are implemented by the case-local runtime."]
    (folder/"options.opt").write_text("\n".join(lines)+"\n")
    header = f"{len(PROFILE_FIELDS)}\t{len(spec['species'])}\n" + "\t".join(PROFILE_FIELDS + spec["species"])
    np.savetxt(folder/"profile.dat", profile, fmt=["%d", "%.17g"]+["%.16E"]*(profile.shape[1]-2),
               delimiter="\t", header=header, comments="")
    # Yuhi stores one flux per line from long to short wavelength. The Mars
    # optical tables retain their original ascending, uniform 1 nm grid.
    np.savetxt(folder/"solar_flux.txt", solar[::-1,1], fmt="%.16e")
    (folder/"photolysis_channels.json").write_text(json.dumps(photo,indent=2))
    (folder/"case_settings.json").write_text(json.dumps(cfg,indent=2))
    print(f"Workbook exports: {folder}")


def generate_network(spec, thermal, photo, build_dir, stage):
    """Run the shared PATMO generator in a disposable working directory."""
    (stage/"src_f90").mkdir()
    (stage/"data/parseReference").mkdir(parents=True)
    for name in ("kida", "thermochemistry"):
        (stage/"data"/name).symlink_to(ROOT/"data"/name, target_is_directory=True)
    (stage/"build").symlink_to(build_dir, target_is_directory=True)
    masses = spec["atomic_mass_u"]
    reference = [f"{a} {mass*AMU_G:.17e}" for a,mass in masses.items()]
    reference.append(f"O(1D) {masses['O']*AMU_G:.17e}")
    (stage/"data/parseReference/reference.dat").write_text("# Conventional neutral atomic masses, g; identical O/O(1D)\n"+"\n".join(reference)+"\n")
    for name in ("patmo_commons.f90",):
        shutil.copyfile(ROOT/"src_f90"/name,stage/"src_f90"/name)
    for name in ("patmo_utils.f90","patmo_rates.f90","patmo_ode.f90"):
        shutil.copyfile(CASE/"runtime"/name,stage/"src_f90"/name)
    import patmo_options,patmo_network,patmo_reaction,patmo_commons,patmo_rates,patmo_utils
    inputs = build_dir/"inputs"
    opts = patmo_options.options(str(inputs/"options.opt"))
    opts.network = str(inputs/opts.network)
    network = patmo_network.network(opts)
    network.loadNetwork()
    for i,r in enumerate(photo,1):
        reaction = patmo_reaction.reaction()
        reaction.parse([str(len(thermal)+i),r[1],"","",r[2] or "",r[3] or "",r[4] or "","0d0"], ["idx","R","R","R","P","P","P","rate"])
        reaction.index=len(thermal)+i
        reaction.photoIndex=i
        network.photoReactions.append(reaction)
    # Explicit forward low-temperature mechanism. Do not synthesize thermal
    # reverse reactions from high-temperature thermochemistry automatically.
    network.reverseReactions=[]
    actual_species=network.getSpecies()
    order=[s.name for s in actual_species]
    if set(order) != set(spec["species"]):
        fail(f"Generated species mismatch: {set(order)^set(spec['species'])}")
    patmo_commons.buildCommons(network,opts)
    patmo_utils.buildUtils(network)
    patmo_rates.buildRates(network)
    network.buildODE(opts)
    return order, {s.name:s.mass/AMU_G for s in actual_species}


def build_sources(spec,cfg,profile,thermal,photo,solar,build_dir):
    original_dir = Path.cwd()
    original_mpl = os.environ.get("MPLCONFIGDIR")
    with tempfile.TemporaryDirectory(prefix="patmo-mars-") as work:
        stage = Path(work).resolve()
        sys.path.insert(0, str(ROOT/"src_py"))
        try:
            os.environ["MPLCONFIGDIR"] = str(stage/".mplconfig")
            os.chdir(stage)
            order, mass_u = generate_network(spec, thermal, photo, build_dir, stage)
        finally:
            os.chdir(original_dir)
            sys.path.pop(0)
            if original_mpl is None:
                os.environ.pop("MPLCONFIGDIR", None)
            else:
                os.environ["MPLCONFIGDIR"] = original_mpl
    for name in ("patmo_parameters.f90","patmo_photo.f90","patmo.f90"):
        shutil.copyfile(CASE/"runtime"/name,build_dir/name)
    for name in ("patmo_commons","patmo_utils","patmo_rates","patmo_ode","patmo_parameters","patmo_photo","patmo"):
        if "#PATMO" in (build_dir/(name+".f90")).read_text():
            fail(f"Unexpanded generator marker in {name}.f90")
    shutil.copyfile(CASE/"runtime/Makefile",build_dir/"Makefile")
    shutil.copyfile(CASE/"test.f90",build_dir/"test.f90")
    for name in ("profile.dat", "solar_flux.txt"):
        shutil.copyfile(build_dir/"inputs"/name,build_dir/name)
    for name in ("opkda1.f","opkda2.f","opkdmain.f"):
        source, target = ROOT/"solvers"/name, build_dir/name
        if not target.is_file() or sha(source) != sha(target):
            shutil.copyfile(source,target)
    columns=[spec["species"].index(s)+5 for s in order]
    ordered_profile=np.c_[profile[:,:5],profile[:,columns]]
    np.savetxt(build_dir/"elements.dat",np.array([spec["atoms"][s] for s in order]),fmt="%d")
    constants={"kb":1.380649e-16,"amu":AMU_G,"surface_g":cfg["surfaceGravity"],"planet_radius":cfg["planetRadius"],
               "cell_width":cfg["cellThickness"]*100.,"solar_mu":math.cos(math.radians(cfg["zenith_angle"])),"toa_factor":cfg["TOA_para"],
               "vdep_O3":cfg["deposition_O3"],"vdep_H2O2":cfg["deposition_H2O2"],"alpha_h":cfg["thermalAlpha_H"],
               "solver_rtol":cfg["rtol"],"solver_atol":cfg["atol"],"initial_step":cfg["initialStep_s"],"max_photo_step":cfg["maxPhotoStep_s"],
               "end_time_years":cfg["endTime_yr"],"output_interval":cfg["outputInterval_s"],"steady_tolerance":cfg["steadyFractionPerSol"],
               "solar_min_nm":cfg["wavelengMin"],"solar_width_nm":(cfg["wavelengMax"]-cfg["wavelengMin"])/cfg["photoBinsNumber"]}
    (build_dir/"case_parameters.inc").write_text("! Generated from settings.xlsx\n"+"\n".join(f"real*8,parameter :: {k}={f90(v)}" for k,v in constants.items())+"\n")
    with tempfile.NamedTemporaryFile(dir=build_dir,prefix=".photolysis-",delete=False) as temp:
        optical_temp=Path(temp.name)
    try:
        optics=write_optics(optical_temp,solar,profile[:,4],order,photo)
        optical_temp.replace(build_dir/"photolysis.bin")
    finally:
        optical_temp.unlink(missing_ok=True)
    # Independent vectorized quadrature to verify the binary layout, layer order,
    # one-time diurnal factor, and half-cell optical depth in the Fortran loader.
    binary = read_optics(build_dir/"photolysis.bin")
    parent, temp_index, absorber, weight, tables = binary
    nz, nq, nr, na = len(temp_index), len(parent), tables.shape[1]-len(absorber), len(absorber)
    if (nz,nr) != (len(profile),len(photo)):
        fail("Unexpected spectral quadrature dimensions")
    # Process each unique T independently to avoid materializing repeated tables.
    layer=np.zeros((nz,nq))
    for it,tab in enumerate(tables):
        sel=temp_index==it
        layer[sel]=ordered_profile[sel,5:][:,absorber] @ tab[:na] * constants["cell_width"]
    tau=np.cumsum(layer[::-1],axis=0)[::-1]-.5*layer
    incident=solar[parent,1]*weight*cfg["TOA_para"]*np.exp(-np.minimum(700,tau/constants["solar_mu"]))
    expected_j=np.empty((nz,nr))
    for it,tab in enumerate(tables):
        sel=temp_index==it
        expected_j[sel]=incident[sel] @ tab[na:].T
    np.savetxt(build_dir/"expected_photorates.dat",expected_j,fmt="%.16e")
    reactions = (build_dir/"reactionsVerbatim.dat").read_text().splitlines()
    write_review(build_dir/"xsecs", 1, profile, order, reactions, binary)
    print(f"xsecs: {nr} channels, {na} absorbers, {nq} resolved points, {len(tables)} temperatures")
    if not 43.9<mass_u["CO2"]<44.1 or not 39.9<mass_u["Ar"]<40.1:
        fail("Generated molecular mass check failed")
    manifest={"case":"modern_mars","status":"prepared and generated; integration not performed", "thermal_reactions":len(thermal), "photo_reactions":len(photo),
              "species_order":order,"mass_u":mass_u,"optics":optics,"settings":cfg,
              "input_sha256":{name:sha(CASE/name) for name in ["reaction_network.xlsx","settings.xlsx","profile.xlsx","solar_flux.xlsx"]},
              "runtime_sha256":{name:sha(build_dir/name) for name in ("profile.dat","solar_flux.txt","elements.dat","photolysis.bin","expected_photorates.dat")},
              "source_sha256":{str(p.relative_to(ROOT)):sha(p) for p in list((CASE/"runtime").glob("*.f90"))+list((CASE/"tools").glob("*.py"))+list((ROOT/"src_py").glob("*.py"))
                               +[CASE/"runtime/Makefile",CASE/"test.f90",CASE/"compile_modern_mars.sh",CASE/"tools/species.json",CASE/"reference/manifest.json",ROOT/"src_f90/patmo_commons.f90"]
                               +[ROOT/"solvers"/name for name in ("opkda1.f","opkda2.f","opkdmain.f")]},
              "note":"Compile and RHS checks are separate from steady-state/observational validation."}
    (build_dir/"build_manifest.json").write_text(json.dumps(manifest,indent=2))
    print(f"Generated {len(order)} species, {len(thermal)} thermal + {len(photo)} photo reactions in {build_dir}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=ROOT/"build",
                        help="Directory for generated Fortran and runtime inputs")
    parser.add_argument("--inputs-only", action="store_true", help="Validate and export workbooks into <build-dir>/inputs only")
    args = parser.parse_args()
    build_dir = args.build_dir.resolve()
    protected = (CASE, ROOT/"mars_v1", ROOT/"mars_v2", ROOT/"mars_v3")
    if build_dir == ROOT or any(p == build_dir or p in build_dir.parents for p in protected):
        fail("Select a build directory separate from the case inputs and archived models")
    inputs=validate_inputs()
    write_inputs(*inputs,folder=build_dir/"inputs")
    print(f"Maximum duration: {inputs[1]['endTime_yr']:g} Earth years")
    if not args.inputs_only:
        build_sources(*inputs,build_dir=build_dir)


if __name__=="__main__":
    try:
        main()
    except (ValueError,KeyError,FileNotFoundError) as exc:
        raise SystemExit(f"modern_mars input error: {exc}")
