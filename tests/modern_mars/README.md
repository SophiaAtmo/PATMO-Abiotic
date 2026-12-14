# PATMO Modern Mars v3

一维火星中性大气模型，含 110 层、15 个物种、36 条热反应和 14 条光解反应。默认从给定剖面出发，最多运行 **30 个地球年**，每个火星日输出一次。自适应光解更新和中间步骤的精简光谱积分均开启。

## 编译和运行

在项目根目录执行下列命令。需要 Bash、Python 3、NumPy、openpyxl、Matplotlib、GNU Fortran 和 make。编译脚本会先检查输入、初始光解率和元素收支。

~~~bash
bash tests/modern_mars/compile_modern_mars.sh
cd build
./test --show-settings
./test
~~~

最后一行启动积分，会覆盖本目录已开启的同名结果。如果只想检查输入和参数，执行到第三行即可。可以用 `PATMO_MARS_BUILD_DIR` 指定独立的构建目录，用 `PATMO_PYTHON` 和 `FC` 指定 Python 和 Fortran 编译器。

## 日常修改的四个输入

| 工作簿 | 工作表 | 内容 |
|---|---|---|
| [settings.xlsx](settings.xlsx) | Settings | 网格、辐射几何、边界和积分参数。C23 为时长上限，单位为地球年 |
| [profile.xlsx](profile.xlsx) | Profile | 层中心高度（km）、Kzz（cm² s⁻¹）、温度（K）和各物种数密度（molecule cm⁻³）。dummy 列固定为 0 |
| [reaction_network.xlsx](reaction_network.xlsx) | Thermal、Photolysis | 热反应方程、速率表达式和光解分支。通道键须与光化学代码对应 |
| [solar_flux.xlsx](solar_flux.xlsx) | Solar | 火星轨道光子通量（photon cm⁻² s⁻¹ nm⁻¹）。波长从 120.5 至 799.5 nm 递增，步长 1 nm |

修改工作簿后重新运行编译脚本。[test.f90](test.f90) 是 Fortran 主程序。`runtime/` 提供火星专用模板和 Makefile，`tools/` 负责生成和校验，`reference/` 提供 25 份光学数据及[来源和校验值](reference/manifest.json)。

## 检查输入与光谱

下列选项在项目根目录使用。所有生成文件都放在构建目录中。

| 命令 | 作用 |
|---|---|
| `bash tests/modern_mars/compile_modern_mars.sh --inputs-only` | 验证工作簿和参考数据，刷新 `build/inputs/` 中的六份文本导出件。保留已有运行输入和程序 |
| `bash tests/modern_mars/compile_modern_mars.sh --generate-only` | 生成 Fortran 源码、运行输入、截面审阅表和 Makefile。之后可执行 `make -C build` 和 `make -C build check` |
| `python3 tests/modern_mars/tools/export_xsecs.py build --layer 51` | 从已生成的光学数据导出指定层的截面至 `build/xsecs/layer_051/` |

`build/inputs/` 包含 `options.opt`、`reaction_network.ntw`、`profile.dat`、`solar_flux.txt`、`case_settings.json` 和 `photolysis_channels.json`。其中网络路径相对于 `options.opt` 所在目录。太阳谱按波长递减顺序导出，每行一个光子通量。完整生成时，程序会将剖面和太阳谱复制到 `build/` 供运行使用。

模型从 `build/photolysis.bin` 读取光学数据。`build/xsecs/` 中的文本表仅供审阅，约 910 MB。各层对应的温度表见 `xsecs/full_resolution/README.md`，主波格和反应编号见 `xsecs/README.md`。更改光谱时请同时核对光学数据、[积分网格](tools/spectral_grid.py)与[光解分支](tools/photolysis.py)，然后重新生成模型。

## 分享

已有匹配版本的 PATMO 时，保留整个 `tests/modern_mars/` 目录。独立分享还需要项目根目录中的 `src_py/`、`src_f90/`、`data/` 和 `solvers/` 下的配套文件。构建目录、历史计算结果和验证报告均可省略。

## 修改运行时间和输出

永久调整时长时修改 `settings.xlsx` 的 `Settings!C23`，保存后重新编译。每个地球年按 365.25 天换算。单次修改可在 `build/` 中创建 `run.nml`。以下示例只把时长上限改为 1 个地球年。

~~~fortran
&mars_run
  end_time_yr = 1.0
/
~~~

在 `build/` 运行 `./test --show-settings run.nml` 预览参数，执行 `./test run.nml` 开始积分。短时间试算可以改用 `end_time_s`，两个时长参数只能指定一个。默认运行直接执行 `./test`，无需额外配置。

| 选项 | 作用 |
|---|---|
| `output_interval_s` | 输出间隔，默认 88,775.244 秒 |
| `output_species` | 控制物种 CSV 的列和顺序。例如 `output_species = 'CO', 'O2', 'H2O', 'O(1D)'`。全物种历史及收支计算保留所有物种 |
| `write_*` | 按下表控制文件输出。关闭某项会保留目录中已有的同名文件 |
| `stop_at_steady` | 是否在连续三次满足趋势阈值后提前停止 |
| `adaptive_photo`、`reduced_spectrum` | 默认均为 `.true.`。如需复现旧算法，可自建 `v2_reference.nml`，在 `&mars_run` 中将两项均设为 `.false.` |

`./test --check-inputs` 重新检查初始速率和收支。`./test --check-last` 读取当前目录的 `mars_profiles.dat`，用当前模型参数重新计算末态趋势、顶层压力和氢收支。请确认历史文件与当前输入匹配。这两个命令均不推进时间。

## 输出文件

每次运行在当前目录写入同名结果并覆盖已启用的输出。时间列 `time_s` 是实际积分时间，`altitude_km` 是层中心。时间序列包含初始、定间隔以及实际停止时刻。

| 文件 | 时刻与物理量 | 控制项 |
|---|---|---|
| `mars_profiles.dat` | 110 层的温度、总数密度及各物种数密度（molecule cm⁻³）时间序列 | `write_profiles` |
| `mars_boundary_fluxes.dat` | 逐物种底、顶及储库交换（molecule cm⁻² s⁻¹） | `write_boundary` |
| `mars_reaction_columns.dat` | 50 条反应的瞬时柱事件率（events cm⁻² s⁻¹） | `write_reactions` |
| `mars_species_columns.csv` | 各物种柱丰度时间序列，逐层累加 nᵢ Δz（molecule cm⁻²） | `write_columns` |
| `mars_element_columns.csv` | 全大气总柱质量（g cm⁻²）及 C、H、O、N、Ar 的原子柱丰度（atom cm⁻²）时间序列 | `write_columns` |
| `hydrostat.out`、`hydrostatEnd.out` | 初始和停止时的压力（Pa）、温度、总数密度、Kzz 和重力。压力由全部气体的 n k_B T 得到 | `write_hydro` |
| `final_species_number_density.csv`、`final_species_mixing_ratio.csv` | 停止时逐层数密度（molecule cm⁻³）及相对全部湿空气的数混合比 | `write_species` |
| `jvalue.dat` | 停止时各层的光解率（s⁻¹）。表头给出 J1–J14 和网络编号 37–50，反应式见 `reactionsVerbatim.dat` 的对应行 | `write_j` |
| `opacity.dat` | 停止时 110 层 × 680 主波格。每格给出波长中心（nm）、光子加权平均垂直光深以及 60° 直射透过率。透过率由各细谱点透过率加权求和，两项均无量纲 | `write_opacity` |
| `Transport_final.csv` | 停止时各物种通过 111 个界面（0–110 km）的通量，向上为正（molecule cm⁻² s⁻¹）。含底部沉降和顶部逃逸。储库交换单列在边界文件中 | `write_transport` |

默认每个火星日输出一次，若未提前停止，运行 30 个地球年预计写出 10,666 帧，包含初态和最后不足一个火星日的末态。光解默认根据光解率变化自适应更新，最长间隔为 1 个火星日。工作簿设定的 10⁴ s 是原版和回退用的参考上限。温度给定，化学速率随 RHS 的实际总密度更新。DLSODES 使用 MF=222 的数值稀疏 Jacobian。稳态候选判据为所有真实物种的最大归一化瞬时趋势小于每 sol 10⁻⁶，连续三个输出时刻成立。归一化下限为当地总密度的 10⁻²⁰ 或绝对容差。达到截止时间不等于达到稳态。

积分结束时会报告最大趋势的物种与高度、最高层压力相对初态的倍数、压力向上增加的界面数（若存在），以及逃逸、沉降和二者差额的 H₂ 当量。关闭文件输出不影响收敛计算。未启用的同名文件会保留旧值，分析前请核对 `time_s`。定量使用前仍需验证高层静力平衡、长期收敛、网格和顶高敏感性、低温数据、元素和氧化还原收支以及观测符合度。

参考边界及 T/Kzz 形式取自 [Wogan et al. 的固定版本 v1.0.0](https://github.com/Nicholaswogan/SolarSystemExploration/tree/v1.0.0)（[归档 DOI/记录](https://zenodo.org/records/16509802)）。本版改变了水处理、N₂/Ar 区分、光谱和网络，属于独立案例，不应标为复现其标准解。

## 基线参数与物种

| 项目 | 默认输入 | 解释 |
|---|---|---|
| 网格 | 0–110 km，110 层，每层 1 km | 高度列为层中心：0.5、1.5、…、109.5 km |
| 参考地表压力 | 630 Pa | 用于构造初始静力剖面；运行中由数密度和给定 T 决定压力 |
| 重力 | 地表 371 cm s⁻² | 随高度按 `g0*(R/(R+z))²` 变化，R=3389.5 km |
| 温度 | `max(211−1.4*z_km,141)` K | 根据 Wogan v1.0.0 火星输入构造；不给予气候反馈 |
| Kzz | 20 km 以下 10⁶ cm² s⁻¹；以上 `10⁶*(n/n20)^−0.5` | 同参考的形式，使用本案例密度；顶部约 2.567×10⁸ cm² s⁻¹ |
| 初始干空气组成 | CO₂ 0.951、N₂ 0.0259、Ar 0.0194、O₂ 0.00161、CO 0.00058、H₂ 15 ppm，随后归一化 | 前五项参照 Trainer et al. 的近地组成；H₂ 为初值假设；它们不是输出拟合目标 |
| 水汽 | `min累计(300 ppm, p_ice(T)/P)` | 冷阱后不重新增加混合比；水汽**数密度剖面固定** |
| 太阳谱 | 680 个 1 nm bin，边界 120–800 nm | 保留每格总光子数，120–130 和 175–205 nm 在格内积分 |
| 辐射几何 | SZA=60°，TOA 系数=0.5 | 日平均近似；只应用一次 0.5，不再次乘 1/1.524² |
| 下边界 | 第一层 CO₂/N₂/Ar 数密度固定；O₃、H₂O₂ 沉降速度各 0.02 cm s⁻¹ | 第一层位于 0.5 km；不是严格表面 ghost-cell 分压条件 |
| 上边界 | H/H₂ 扩散限制逃逸，其余零通量 | 在中性柱上边界参数化；不预测热层或离子逃逸 |

15 个物种为：`CO2, CO, O, O(1D), O2, O3, H, H2, OH, HO2, H2O, H2O2, HOCO, N2, Ar`。无地球硫循环、CH₄ 生物源、降雨清除或硫酸盐凝结。

默认初始干空气平均质量为 43.48638 u；CO₂ 为 44.0095 u。原子质量使用常规天然丰度值（H=1.00794，C=12.0107，N=14.0067，O=15.9994，Ar=39.948 u），属于本案例的质量约定，不是火星同位素丰度的推导结果。O 与 O(¹D) 使用相同化学质量，忽略电子激发能的质量贡献。

初始水柱约 17.51 precipitable μm，是由默认剖面计算得到的值；顶部水汽约 0.191 ppm。二者都是模型输入构造结果，不是测量。冰面饱和蒸汽压使用 [Murphy & Koop (2005), Eq. 7](https://doi.org/10.1256/qj.04.94)。水库维持给定剖面所需的隐含源汇在运行时单独输出。

**修改压力、温度、网格或组成时，需要同步修改 `profile.xlsx`。** `surfacePressure_Pa` 是初始剖面的参考元数据，改变该单元格不会自动缩放数密度；编译器会核查它与近地数密度的一致性。`dummy` 列保持 0，实际分子扩散按物种在运行时计算。表内密度不是 mixing ratio，也不是 ppbv。

## 反应表示与来源

网络有 36 条热反应和 14 条光解反应，总计 50 条。热反应取自 Chaffin 的中性网络，并加入 O(¹D)+N₂ 猝灭反应。光解 J1–J13 保留原运行编号 37–49，J14（H₂O → H + H + O）追加为 50。[Chaffin 网络](https://github.com/planetarymike/chaffin_natgeo_mars_photochemistry/blob/master/setup_photochemistry.jl) · [JPL 表 1-1，A7](https://jpldataeval.jpl.nasa.gov/pdf/JPL%2010-6%20Final%2015June2011_20110620.pdf)

- 工作簿前八列使用 `@format:idx,R,R,R,P,P,P,k`。导出文件使用的标记是 `@format:idx,R,R,R,P,P,P,rate`。速率表达式的逗号在 `.ntw` 中转成分号，由 PATMO 解析器恢复。
- 相同化学计量重复填写物种，例如 2OH 写成两个 `OH`。同一反应式的 HO₂ 自反应两项合并在一个有效速率中。
- `M` 不作为物种独立积分。需要总碰撞体的系数显式乘 `ntotAll(icell)`；显式 N₂/CO₂ 三体反应则在反应物和产物中保留真实碰撞体，不能再乘一次密度。
- `falloff(k0,kinf,n)` 使用 `Pr=k0*n/kinf`、`F=0.6^[1/(1+log10(Pr)^2)]`、`k=k0*n*F/(1+Pr)`。`chemact` 用于 CO+OH 的直接 CO₂+H 分支，分子为 `k0*F`，与单独的 HOCO 稳定化分支同时使用。
- Chaffin 的 `threebodyca` 原始代码在分母和 `log10` 中使用了不一致的密度比。本实现统一使用无量纲 `Pr=k0*n/kinf`，并在反应行中说明该差异。CO+OH 两分支仍应在论文阶段与最新评价资料逐项复核，不能称为原模型的严格复现。分支定义可核对 [IUPAC HOx_VOC10](https://iupac-aeris.ipsl.fr/datasheets/pdf/HOx_VOC10.pdf)。
- 141–210.3 K 下有些系数属于低温外推。各反应的有效温度范围和模型敏感性仍需逐项评估。
- 不自动添加热化学逆反应，不调用 KIDA 额外网络，也不自动导入地球目录内的光反应。

## 光化学

太阳输入仍是火星轨道处的 LISIRD/WHI 光子谱，边界为 120–800 nm，共 680 个可编辑的 1 nm 格。初态、各输出时刻和终态对 48,437 个积分点分别计算光学厚度和透射，再把分支光解率相加。中间步骤默认用 9,953 个积分点估算相对变化，逐层逐通道用全谱值校正。τ 包含上方整层和本层半层。每次更新使用当时的物种数密度。[太阳工作簿](solar_flux.xlsx) · [细谱与光子权重](tools/spectral_grid.py) · [Fortran 辐射积分](runtime/patmo_photo.f90)

`J_r(z) = 0.5 Σ_b F_b Δλ_b Σ_{q∈b} w_bq σ_r(q,T_z) exp[−min(700, τ_q(z)/μ)]`

F_b 的单位为 photon cm⁻² s⁻¹ nm⁻¹，Δλ_b = 1 nm，w_bq 是该格落在点 q 的光子份额，逐格求和为 1。μ = cos 60°，σ_r 是分支截面（cm² molecule⁻¹）。日距已计入 F_b，昼夜因子在辐射积分中施加一次。J 的单位为 s⁻¹，乘本层母体数密度得到事件率。

| 波段 | 运行时的积分和数据 |
|---|---|
| 120–130 nm | O₂ 采用 MPI‑Mainz 收录的 Lu 等 303.7 K 实测截面。121.40–121.90 nm 换用 Lewis 等的 84、203、288 K 截面，按本层温度线性插值。除 121–122 nm 外，积分步长为 0.005 nm。Lu 表原始采样为 0.02 nm。[Lu 数据](https://www.uv-vis-spectral-atlas-mainz.org/uvvis/cross_sections/Oxygen/O2_Lu%282010%29_303.7K_115-180nm.txt) · [Lewis 等](https://doi.org/10.1029/JA088iA06p04935) |
| 121–122 nm | 步长至多 0.0005 nm。采用 Gunár 等表 A.1 的 SOHO/SUMER 静日整日面线型，中心为 121.567 nm。将能量谱乘波长转为相对光子谱，以两翼端点的直线为连续背景，扣除后归一化。工作簿相邻两格的平均通量估计均匀背景，上限为本格总量。当前 1.683% 光子分给背景，98.317% 分给谱线，合计 1.5401124×10¹¹ photon cm⁻² s⁻¹。线型用于分配本格光子。[太阳线型及原表](https://doi.org/10.1051/0004-6361/202039348) |
| 175–205 nm · O₂ | 175.000–175.439 nm 用 Lu 总截面。175.439–204.080 nm 逐波数使用 Minschwaner 温度相关的 Schumann–Runge（SR）系数，保留原始 0.5 cm⁻¹ 节点并二等分。全段另设最大 0.0025 nm 步长。193 nm 起将原有 Herzberg 连续项连接至 196.4 nm，再接 Coquart 等 219 K 的连续吸收至 205 nm。该表已扣除 SR 和 Rayleigh，各成分各用一次。205 nm 起沿用 O₂ 基表。[SR 系数](https://doi.org/10.1029/92JD00661) · [Herzberg 连续吸收](https://doi.org/10.1016/0032-0633%2890%2990093-6) |
| 175–205 nm · CO₂ | 采用 Parkinson 等的细谱形状。在数据覆盖的完整 1 nm 格内，从原始消光中扣除超过原案例吸收均值的正偏量，再将非负谱形归一至已扣 Rayleigh 的旧表均值。冷端在 192 nm、暖端在 199 nm 起分别转用 Broussard 等的 195 K、300 K 推荐弱吸收表。两端按温度线性插值，199 nm 以下的实测暖端为 295 K，199–205 nm 暖端为 300 K。205 nm 起本案例截断 CO₂ 吸收。长波延伸和拼接引入模型不确定性。[实测细谱](https://doi.org/10.1016/S0301-0104%2803%2900146-0) · [弱吸收处方](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513620/) |
| 其余波段 | 130–175 nm、205–800 nm 各用原 1 nm 格。除 Lyman‑α 格外，细化波段内的入射光子按波长宽度分配。 |

| 物种 | 吸收与解离分支 |
|---|---|
| CO₂ | Lyman‑α 格用 Yoshino 等的 195、295 K 细谱。J1、J2 在 167 nm 切换。低于 195 K 的 99 层使用冷端表。[截面文件与来源](reference/manifest.json) |
| O₂ | 121–122 nm 的 J4 取 Lacoursière 等表 II 的 O(¹D) 产率，J3 取其补数。121.243–121.907 nm 线性插值，重复波长取均值，测量值限于 [0,1]，两端向 121、122 nm 的 J4 = 1 线性衔接。室温产率谱用于全部高度，截面的温度变化单独计算。短于 175 nm 的其余波格近似取 J4 = 1。175–242.3 nm 取 J3 = 1，242–243 nm 波格的解离比例为 0.30，更长波格保留非解离吸收。[实测分支](https://doi.org/10.1063/1.477852) · [JPL 截面及产率评价](https://jpldataeval.jpl.nasa.gov/pdf/NASA-JPL%20Evaluation%2019-5.pdf#page=557) |
| O₃ | 185.5–399.5 nm 原表和 400 nm 起的 Chappuis 表。O(¹D) 产率公式采用 200–320 K 端点。 |
| OH | SwRI 的两条产物截面分别给出 J7 和 J8。121–122 nm 逐点插值 J8，J7 在该格为零。其他格沿用积分至 279 nm 和 194 nm 的两条分支，二者合计为 OH 吸收。[原始表](reference/OH.dat) |
| H₂O | 主表覆盖 121.5–219.5 nm，121.40–121.90 nm 换用 Lewis 等 235 K 实测截面。121–122 nm 全格的 J10/J11/J14 产率为 0.78/0.11/0.11。其余短于 145 nm 的格为 0.89/0.11/0，再长为 1/0/0。J10 合计两种 OH 电子态。[水的线区截面](https://doi.org/10.1029/JA088iA06p04935) · [产率实验](https://doi.org/10.1063/1.466880) |
| HO₂、H₂O₂ | HO₂ 使用 190–250 nm 的 JPL 解析式。H₂O₂ 在 190.5–259.5 nm 由 m² 换成 cm²，260.5–349.5 nm 用 200–400 K 温度拟合。[实现与单位](tools/photolysis.py) |

O₃ 在 185 nm 以下、H₂O 在首个 120–121 nm 波格、H₂O₂ 在短波覆盖外仍按零截面处理。O₂ 在线芯以外的远紫外截面沿用室温数据，CO₂ 弱尾依赖选用的处方。太阳线型代表静日，175–205 nm 未加入格内太阳 Fraunhofer 结构。本案例计算中性气体的直接吸收，顶界为 110 km，散射、粉尘、云及 EUV 电离均在此计算范围外。[数据及校验和](reference/manifest.json)

## 输运、边界与预算

[输运模块](runtime/patmo_ode.f90)按 [PATMO 附录 A 式（7）](https://doi.org/10.2343/geochemj.GJ23004) 分别计算涡扩散和分子扩散。取向上为正，`n_i` 为物种数密度，`n` 为当前总数密度，`m_mean` 为当前平均分子质量。

```text
Phi_eddy = -Kzz * (dn_i/dz + n_i * (m_mean*g/(k*T) + dlnT/dz))
Phi_mol  = -D_i * (dn_i/dz + n_i * (m_i*g/(k*T) + (1+alpha_i)*dlnT/dz))
Phi_i    = Phi_eddy + Phi_mol
```

本案例的 `density_flux` 在相邻层中心之间对两项分别做指数拟合。界面 Kzz 取相邻层的算术平均，Dᵢ 用界面温度计算的 bᵢ 除以两侧总数密度的算术平均。每项的无量纲漂移 ψ 为其重力项乘层心距离，再加上相应温度系数乘 `ln(T上/T下)`。当 `n_i(上) = n_i(下) exp(−ψ)` 时，该项通量为零。

`b_i=D_i*n` 的单位为 cm⁻¹ s⁻¹。H 为 `8.4e17*T^0.597`，H₂ 为 `2.23e17*T^0.75`，其余中性气体为 `1e17*T^0.75`。这些是 Chaffin 模型采用的 CO₂ 背景近似，普通重物种共享近似 b。H/H₂ 的热扩散因子为 −0.25，其余为 0。

各层用同一个界面通量取散度，因此输运柱积分只留下边界通量。上边界 H/H₂ 的扩散限制通量为 `b_i*f_i*max(m_mean-m_i,0)*g/(k*T)`。沉降面通量为 `v_dep*n_bottom`，再除以层厚进入第一层方程。

维持 H₂O 全柱以及 CO₂/N₂/Ar 第一层数密度的外部源汇单独记为 `reservoirFlux`，正值为向大气供给。下式给出瞬时元素预算。

`d(元素柱量)/dt = sum_species[元素计量 * (lowerFlux - upperFlux + reservoirFlux)]`

取 CO₂、H₂O、N₂ 为参考态，Ar 为惰性气体，四个固定库交换元素时的直接净 H₂ 当量均为零。稳态的还原当量收支由 H/H₂ 逃逸与 O₃/H₂O₂ 沉降约束。储库交换和各边界通量均单独输出。
