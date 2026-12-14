"""Export review tables from the exact optical arrays used by modern Mars.

The Fortran integrator reads photolysis.bin.  No chemistry or spectra are
recomputed here.  Only the wavelength coordinates come from spectral_grid.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np

from spectral_grid import CENTERS, incident_weights, spectral_grid

# Match src_py/patmo_photochemistry.py, using nm for wavelength.
HC_EV_NM = 4.135667662e-15 * 2.99792458e10 * 1e7


def read_optics(path, *, map_tables=False):
    """Keep the original bulk read for validation. Map single-layer exports on demand."""
    with path.open("rb") as f:
        version, nb, nq, nr, nz, na, nt = map(int, np.fromfile(f, "<i4", 7))
        if version != 2 or nb != len(CENTERS) or nq < nb or min(nr, nz, na, nt) < 1:
            raise ValueError("Unexpected Mars optics version or grid size")
        parent = np.fromfile(f, "<i4", nq) - 1
        level = np.fromfile(f, "<i4", nz) - 1
        absorber = np.fromfile(f, "<i4", na) - 1
        weight = np.fromfile(f, "<f8", nq)
        offset = f.tell()
        shape = (nt, na+nr, nq)
        if path.stat().st_size != offset + 8*nt*(na+nr)*nq:
            raise ValueError("Incorrect photolysis.bin length")
        if map_tables:
            tables = np.memmap(path, "<f8", mode="r", offset=offset, shape=shape)
        else:
            tables = np.fromfile(f, "<f8").reshape(shape)
    return parent, level, absorber, weight, tables


def write_table(path, header, values):
    # One comment line as in Yuhi. 17 significant digits preserve doubles.
    np.savetxt(path, values, fmt="%.17g", header=header, comments="#")


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_full_resolution(folder, profile, temperatures, optics, grid, names, channels):
    """Write one wavelength-resolved table per temperature and map it to every layer."""
    parent, level, absorber, weight, tables = optics
    dest = folder / "full_resolution"
    dest.mkdir(exist_ok=True)
    binary = folder.parent / "photolysis.bin"
    with binary.open("rb") as f:
        dims = np.fromfile(f, "<i4", 7).tolist()
    columns = ["solar_row", "wavelength_nm", "width_nm", "photon_weight"]
    columns += ["abs_" + name for name in names]
    for j, reaction in enumerate(channels, 1):
        columns.append(f"J{j}_" + reaction.replace(" -> ", "__").replace(" + ", "_"))

    # Bin IDs in photolysis.bin count up from 120 nm. The review files follow
    # solar_flux.txt, whose first row is the long-wavelength end of the spectrum.
    values = np.empty((len(parent), len(columns)))
    values[:, :4] = np.column_stack((len(CENTERS)-parent, grid.wave, grid.width, weight))
    index = {
        "photolysis_sha256": sha256(binary),
        "header_fields": ["version", "bins", "points", "channels", "layers", "absorbers", "temperatures"],
        "binary_header": dims,
        "absorber_index_1based": (absorber+1).tolist(),
        "columns": columns,
        "tables": [],
    }
    # Build outside the published directory so an interrupted conversion does
    # not leave half-written spectra. Publish the index after the tables.
    with tempfile.TemporaryDirectory(dir=folder, prefix=".spectra-") as tmp:
        stage = Path(tmp)
        for it, temp in enumerate(temperatures):
            label = str(float(f"{temp:.12g}"))
            name = f"table_{it+1:03d}_{label}K.dat"
            values[:, 4:] = tables[it].T
            np.savetxt(stage / name, values[::-1], delimiter="\t", fmt="%.17g",
                       header="\t".join(columns), comments="#")
            index["tables"].append({"table": it+1, "temperature_K": float(temp), "file": name})

        # Consecutive layers can share one table. A repeated, non-contiguous
        # temperature gets a separate link for each run of layers.
        def span(a, b):
            return f"{a:g}" if a == b else f"{a:g} 至 {b:g}"

        rows = []
        bounds = np.r_[0, np.flatnonzero(np.diff(level))+1, len(level)]
        for start, stop in zip(bounds[:-1], bounds[1:]):
            entry = index["tables"][level[start]]
            name = entry["file"]
            rows.append(f"| {span(start+1, stop)} | {span(profile[start,1], profile[stop-1,1])} "
                        f"| {entry['temperature_K']:.12g} | {entry['table']} | [{name}]({name}) |")
        guide = f"""# 按高度查找完整光谱截面

从下表选择层号或层中心高度，点击文件名即可查看对应温度的完整细谱。共 {len(profile)} 层、{len(temperatures)} 套温度表。使用相同温度的层共用一个文件。

每份文件有一行列名和 {len(parent):,} 行数据，按波长从长到短排列。可直接用文本编辑器打开，或按制表符分列导入 Origin。导入时将首行设为列名。数值采用 17 位有效数字，可还原模型中的双精度截面。

| 层号 | 层中心高度（km） | 温度（K） | 表号 | 完整细谱 |
|---|---|---|---|---|
"""
        guide += "\n".join(rows)
        guide += f"""

## 各列的含义

* 第 1 列 solar_row 对应太阳谱文件的数据行号，从 1 开始。同一主波格内可能有多个细谱点。
* 第 2 列 wavelength_nm 和第 3 列 width_nm 分别为积分点波长和波长宽度，单位为 nm。两列来自生成光学表时使用的光谱网格。
* 第 4 列 photon_weight 为该点在主波格内的入射光子权重。每个主波格的权重之和为 1。
* 随后 {len(names)} 列以 abs_ 开头，记录母体总吸收截面，用于计算光学厚度。
* 最后 {len(channels)} 列以 J 编号和反应式标识，记录各分支的有效光解截面。所有截面的单位均为 cm² molecule⁻¹。光解率（s⁻¹）需结合各层实际辐射场另行计算。

例如，查 CO₂ 解离成 CO 和基态 O 的截面时，按 wavelength_nm 选波长，读取 J1_CO2__CO_O 列。abs_CO2 列给出 CO₂ 的总吸收截面。

[反应编号与主波格文件](../README.md) · [逐层温度和表号](../layers.dat) · [文件与二进制字段索引](index.json)

二进制表按波长升序存放。将每个文本表的数据行反向排列后，原主波格编号等于 {len(CENTERS)+1} 减去 solar_row。层到表号的映射见 layers.dat 第 4 列。表号和物种编号均从 1 开始。文件名中的温度便于查找，精确值见 index.json。
"""
        (stage / "README.md").write_text(guide, encoding="utf-8")
        (stage / "index.json").write_text(json.dumps(index, indent=2)+"\n", encoding="utf-8")
        for entry in index["tables"]:
            (stage / entry["file"]).replace(dest / entry["file"])
        for name in ("README.md", "index.json"):
            (stage / name).replace(dest / name)


def write_review(folder, layer, profile, species, reactions, optics, all_temperatures=True):
    """layer is one-based, as in profile.dat. Pass the binary data, not fitted spectra."""
    parent, level, absorber, weight, tables = optics
    grid = spectral_grid()
    if not np.array_equal(parent, grid.parent):
        raise ValueError("Binary parent bins differ from the Mars spectral grid")
    if not 1 <= layer <= len(profile):
        raise ValueError(f"Layer must be in 1..{len(profile)}")
    temperatures, indices = np.unique(profile[:,4], return_inverse=True)
    if not np.array_equal(indices, level) or len(temperatures) != len(tables):
        raise ValueError("Profile temperatures do not match the binary layout")
    if np.any(absorber < 0) or np.any(absorber >= len(species)):
        raise ValueError("Invalid absorber indices in photolysis.bin")
    names = [species[i] for i in absorber]
    nr = tables.shape[1] - len(names)
    channels = reactions[-nr:]
    if len(set(channels)) != nr or list(dict.fromkeys(c.split(" -> ")[0] for c in channels)) != names:
        raise ValueError("Reaction order differs from the optical absorber list")

    # Yuhi order: increasing energy, the same rows as solar_flux.txt.
    wave = CENTERS[::-1]
    left, right = HC_EV_NM/(wave+.5), HC_EV_NM/(wave-.5)
    mid = (left+right)*.5
    selected = level[layer-1]
    z, t = profile[layer-1,1], profile[layer-1,4]
    folder.mkdir(parents=True, exist_ok=True)
    (folder/"absorption").mkdir(exist_ok=True)
    write_table(folder/"photoMetric.dat", " Photochemistry metric: mid, span, left, right (in eV)",
                np.column_stack((mid, right-left, left, right)))
    write_table(folder/"layers.dat", " layer altitude_km temperature_K table_1based",
                np.column_stack((profile[:,0], profile[:,1], profile[:,4], level+1)))

    # Weight by the incident photon fraction actually used within each bin.
    # These averages cannot replace pointwise attenuation at depth.
    def bin_means(table):
        return np.column_stack([np.bincount(parent, weight*s, minlength=len(wave))[::-1] for s in table])

    means = bin_means(tables[selected])
    label = f"layer {layer}, {z:g} km, {t:g} K, incident-photon mean"
    links = []
    for i, name in enumerate(names):
        write_table(folder/"absorption"/(name+".dat"), f"absorption (eV,cm2) for {name} | {label}",
                    np.column_stack((mid, means[:,i])))
    for j, reaction in enumerate(channels, 1):
        fname = reaction.replace(" -> ", "__").replace(" + ", "_") + ".dat"
        if Path(fname).name != fname:
            raise ValueError("Invalid photolysis reaction name")
        write_table(folder/fname, f"xsec (eV,cm2) for {reaction} | J{j}, {label}",
                    np.column_stack((mid, means[:,len(names)+j-1])))
        links.append(f"| J{j} | {len(reactions)-nr+j} | {reaction.replace(' -> ', ' → ')} | [{fname}]({fname}) |")

    # Use the actual unbinned arrays, including any non-dissociating absorption.
    columns = " ".join([f"abs_{s}" for s in names] + [f"J{j}" for j in range(1,nr+1)])
    values = np.column_stack((len(wave)-parent, grid.wave, grid.width, weight, tables[selected].T))
    write_table(folder/"resolved.dat", " solar_row wavelength_nm width_nm photon_weight "+columns, values[::-1])
    if all_temperatures:
        write_full_resolution(folder, profile, temperatures, optics, grid, names, channels)
        with (folder/"by_temperature.dat").open("w") as f:
            f.write("# table_1based T_K wavelength_nm "+columns+"\n")
            for it, temp in enumerate(temperatures):
                data = means if it == selected else bin_means(tables[it])
                np.savetxt(f, np.column_stack((np.full(len(wave),it+1), np.full(len(wave),temp), wave, data)),
                           fmt="%.17g")

    intro = "# Mars 光解截面审阅\n\n"
    if all_temperatures:
        intro += (f"**[按高度和温度查阅全部细谱](full_resolution/README.md)**。"
                  f"{len(profile)} 层对应 {len(temperatures)} 套温度表，每套包含 {len(parent):,} 个光谱积分点、"
                  f"{len(names)} 种母体的总吸收截面和 {nr} 条光解通道的有效截面。\n\n"
                  "## Yuhi 格式的主波格截面\n\n")
    intro += f"""以下两列反应文件取自第 **{layer} 层**，高度 **{z:g} km**，温度 **{t:g} K**。文件名沿用 Yuhi 规则，可用 `*__*.dat` 一次选取全部 {nr} 条光解通道。第一列为能量（eV），第二列为包含产物分支的有效截面（cm² molecule⁻¹）。每个文件有 {len(wave)} 个数据行，顺序与 solar_flux.txt 一致，从 {wave[0]:g} 到 {wave[-1]:g} nm。

| 光解通道 | 反应编号 | 产物分支 | 两列截面 |
|---|---|---|---|
"""
    info = f"""
## 如何核对

* [photoMetric.dat](photoMetric.dat) 按 Yuhi 顺序给出能量中点、宽度、左边界和右边界，单位均为 eV。Mars 主波格按波长等距，能量中点取两个能量边界的算术平均。
* [absorption](absorption/) 中的 {len(names)} 份文件是母体总吸收截面，供检查光学厚度。分支截面用于计算光解，O₂ 的总吸收还含非解离吸收。
* [resolved.dat](resolved.dat) 给出本层全部 {len(parent):,} 个积分点。前四列为太阳谱数据行号（从 1 开始）、实际波长（nm）、波长宽度（nm）及格内入射光子权重。随后是 {len(names)} 列母体总吸收截面和 {nr} 列分支截面。J 列标识光解通道，数值单位为 cm² molecule⁻¹。
* [layers.dat](layers.dat) 给出 {len(profile)} 层的层号、高度、温度和温度表号。
"""
    if all_temperatures:
        info += f"* [by_temperature.dat](by_temperature.dat) 收录全部 {len(temperatures)} 套温度表。前三列为表号、温度（K）、主波格中心（nm），随后各截面列与 resolved.dat 同序。每个表号有 {len(wave)} 行。\n"
    info += """
主波格截面为各细谱点的截面乘以该点入射光子权重后求和。每个主波格内权重之和为 1。以 121.5 nm 为例，筛选 resolved.dat 中 solar_row 为 679 的数据即可核对 Lyman α 波格。

实际积分读取 photolysis.bin，在各细谱点分别计算衰减，再累加光解率。主波格平均截面未计入衰减，不能直接替代细谱积分。编辑审阅文件不会改变模拟结果。
"""
    if all_temperatures:
        info += """
所有高度的细谱已收录在 [full_resolution](full_resolution/README.md)。如需把其他层也导出为独立的 Yuhi 两列文件，可在项目根目录运行以下命令。示例在 xsecs/layer_051 下写出第 51 层，保留本页数据。

```bash
python3 tests/modern_mars/tools/export_xsecs.py build --layer 51
```
"""
    (folder/"README.md").write_text(intro+"\n".join(links)+"\n"+info,encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path, help="Generated modern Mars model directory")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--all", action="store_true", help="Refresh all temperatures and review files")
    mode.add_argument("--layer", type=int, help="Additional Yuhi files for one layer, starting at 1")
    args = parser.parse_args()
    model = args.model
    manifest = json.loads((model/"build_manifest.json").read_text())
    expected_profile = manifest.get("runtime_sha256", {}).get("profile.dat")
    if not expected_profile:  # Older builds stored the exported profile with their sources.
        expected_profile = manifest.get("source_sha256", {}).get("tests/modern_mars/profile.dat")
    if expected_profile and sha256(model/"profile.dat") != expected_profile:
        raise ValueError("Profile differs from the generated model. Check temperatures before export.")
    profile = np.loadtxt(model/"profile.dat", skiprows=2)
    reactions = (model/"reactionsVerbatim.dat").read_text().splitlines()
    optics = read_optics(model/"photolysis.bin", map_tables=True)
    expected = incident_weights(spectral_grid(), np.loadtxt(model/"solar_flux.txt")[::-1])
    if not np.allclose(optics[3], expected, rtol=1e-12, atol=0.):
        raise ValueError("The solar weights do not match this model")
    dest = model/"xsecs"
    if not args.all:
        dest = dest/f"layer_{args.layer:03d}"
    write_review(dest, 1 if args.all else args.layer, profile, manifest["species_order"],
                 reactions, optics, all_temperatures=args.all)
    print(f"Review files written to {dest}")


if __name__ == "__main__":
    main()
