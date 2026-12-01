---
name: cg-md
description: 用 MARTINI 3 粗粒化（CG）自发组装 MD 研究跨膜（TM）螺旋能否自组装成寡聚体及其速率的完整工作流，包括常见错误与处理方法。当用户要做 CG-MD、MARTINI、martinize2/insane 建库、TM 螺旋自发组装/寡聚化、蛋白-蛋白侧向组装动力学，或要解读 CG 组装结果（first-passage time、组装概率、界面验伪）时使用。也用于判断 CG 结果是否可信、是否需要用原子级方法交叉检验。
allowed-tools: Bash(${CLAUDE_SKILL_DIR}/cg_preflight.py *) Read Bash(module load *) Bash(gmx *) Bash(sbatch *) Bash(squeue *)
---

# MARTINI CG 自发组装 MD

使用 MARTINI 3 直接模拟若干条已各自插膜的 TM 螺旋能否自发侧向组装成寡聚体，并得到组装速率与概率。本 skill 包括两部分：

1. 会导致模拟失败或浪费 GPU 机时的建库与运行错误；
2. CG 结果的可信度判断。CG 组装强度排序经常是力场假象，必须用原子级方法（US/PMF）交叉检验。

运行前先检查输入文件：

```bash
python3 ${CLAUDE_SKILL_DIR}/cg_preflight.py PROA_0.itp prod.mdp
```

脚本仅使用 Python 3 标准库，静态检查以下项目：刚性键是否软化、弹性网络是否存在及是否跨链、净电荷（供 genion 中和使用）、末端中性帽、dt ≤ 8 fs、coulombtype = reaction-field。FATAL 项必须在运行前修复。

---

## 五项科学约束

以下约束是本方法成立的前提。违反其中任何一项，组装与否便不再由真实物理作用决定。

1. **弹性网络（EN）只能加在单条链内部，不得跨链。** 应对单个 monomer 分别执行 martinize，从构造上保证 EN 仅存在于链内。不得将整个三聚体一次性 martinize，否则 EN/exclusions 会跨链，相当于人为固定寡聚体，组装成为预设结论。一个 itp 中出现多个 `[moleculetype]`（多链拼装的迹象）时，`cg_preflight.py` 会报告。
2. **末端加中性帽（乙酰化/酰胺化，`martinize2 -nt`）。** 否则孤立短肽的 N/C 端会带有真实全长蛋白中不存在的 ±1 电荷，影响组装能量学。
3. **二级结构必须手动提供给 martinize2。** 设计的短肽在 PDB 数据库中没有条目可供推断螺旋，应对 monomer 运行 DSSP 得到 SS 字符串，再使用 `martinize2 -ss <字符串>`。
4. **膜配方与原子级建模一致。** 脂质种类和比例采用 CHARMM-GUI 的 `[ molecules ]`（本项目 POPC:POPE:POPS≈45:38:16），对称双层，0.15 M NaCl，否则膜环境不可比。
5. **远间距起始，并检查周期镜像。** 三个拷贝应摆放得足够远（质心距 > 盒边/2，使真实距离等于最小镜像距离）。建库后**强制断言**两两最小镜像距离 ≥ 阈值（本项目 7.5 nm），否则组装可能是镜像假象。

---

## 工作流（五步）

按步骤划分目录，每步自包含（脚本、四个变体的产物和日志）；变体作为子目录，重复仅出现在生产步。

1. **martinize**：用 `martinize2`（`vermouth` 包）将每个 monomer.pdb 转为 MARTINI 3。**逐 monomer 执行**，参数为 `-elastic -ef 500 -el 0.5 -eu 0.9`、`-nt`（中性帽）、`-ss <DSSP 串>`。**随后必须运行 `fix_stiff_bonds`（见下文，不可省略）。**
2. **build**：用 PCA 将螺旋轴对齐 z，将三个拷贝摆成等边三角形（centroid 居中），用 `insane.py` 建膜（`-center` 使螺旋跨双层），用 `gmx genion` 按**真实拓扑电荷**中和到 0.15 M NaCl（insane 无法读取 CG 蛋白电荷，须自行计算，`cg_preflight.py` 会报告净电荷），最后检查镜像距离。**run 目录深度须固定**（topol.top 用相对路径 include 力场，本项目要求 3 层深）。
3. **equilibration**：依次执行 EM 和分级平衡（5 fs→10 fs，主链位置约束，末段释放），输出 `eq3.{gro,cpt}`。tcoupl 分 SOLU/MEMBRANE/SOLVENT 三组（由 `gmx select` 建立）。
4. **production**：**dt = 8 fs**，reaction-field（**不可使用 -pme gpu**），`-nb gpu -update cpu`；多重复（以初始方位角实现独立化）× 几十 µs；使用 SLURM，可抢占 QOS 须支持自动续投和 checkpoint 恢复。
5. **analysis**：逐帧计算**链间 BB 骨架珠最小镜像距离**（box-aware，无需 unwrap），采用**阈值与持续时间**判据（本项目 0.65 nm 且 ≥200 ns），按连通分量分级 dimer→trimer，得到 first-passage time 和组装概率。**界面验伪**：比较自组装界面与设计静态界面（recovery/precision/jaccard），剔除 MARTINI 非特异过黏造成的假阳性。

---

## 常见错误

| 错误 | 后果 | 处理方法 |
|---|---|---|
| **未软化刚性键** | martinize2 将环/侧链刚性连接写成 k=1e6 的 *bond*（周期约 30 fs），dt ≥ 15 fs 时必然崩溃 | 用 `fix_stiff_bonds.py` 软化到 **k=1e5**（周期约 90 fs，涨落约 0.005 nm，实质仍为刚性）。**不可转为 constraints**（过耦合的主链约束会导致崩溃） |
| **dt 过大** | 20 fs 约 20 ps 崩溃，15 fs 约 150 ps 崩溃，10 fs 长时间生产中偶发 LJ 硬碰撞崩溃 | 生产使用 **8 fs**，最易崩溃的构型也可稳定运行，机时仅增加约 20% |
| **使用 `-pme gpu`** | MARTINI 使用 reaction-field，启用 PME GPU 会直接 fatal | 仅使用 `-nb gpu`，不使用 `-pme gpu` |
| **GPU update** | 该约束拓扑不支持 GPU update groups，GPU-resident update+constrain 在 step 0 死锁 | **`-update cpu`**（nonbonded 仍在 GPU） |
| **单卡运行多条模拟** | 小体系受 CPU-update 限制，属 latency-bound，聚合吞吐下降；不同卡型差别很小（约 2000–2870 ns/day） | **每卡一条**，通过多卡并行 |
| **可抢占 QOS 未作处理** | 被抢占后丢失进度 | `--requeue` + `-cpt 3`（3 分钟 checkpoint）+ `-cpi` 续跑 + 自动续投（保留卡型/QOS 设置） |
| **DSSP 版本** | vermouth `-dssp` 只支持 v2/v3 CLI；v4 又拒绝空 chain-ID 的 protomer PDB | 用 Biopython 写入 chain A → mmCIF → `mkdssp` → 将 SS 串传给 `martinize2 -ss`（见 `01_martinize/dssp_ss.py`） |
| **insane 报 pkg_resources** | insane 依赖已被移除的 `pkg_resources` | 环境固定 **setuptools<81**，不要升级 |
| **sbatch spool 路径** | sbatch 将脚本复制到 spool，`BASH_SOURCE` 指向 spool，无法定位项目根目录 | 用 `${SLURM_SUBMIT_DIR:-<BASH_SOURCE 兜底>}` 定位根目录 |
| **连续 resid** | 三个拷贝在 tpr 中 resid 连续（1–30/31–60/61–90） | 计算逐残基界面占据率时，将珠映射到**每链本地**残基位，不使用原始 resid |

---

## 结果解读

### 组装判据

- **first-passage time 与组装概率**：稳健，可以报告。
- **`final_state`（末帧分类）不稳健**：链形成三聚体后可能再次解离，末帧口径会**低估**组装。必须与 **`ever_trimer`（曾形成三聚体）** 口径并列报告。例如，某变体 3 条 replica 中末帧只有 1 条为三聚体，但 3 条均记录到 trimer first-passage，即 3/3 曾组装。

### 界面验伪（区分特异组装与过黏）

MARTINI 的蛋白-蛋白相互作用偏强，会产生**非特异聚集假阳性**。因此，仅判断是否组装并不充分，还须检查自组装界面是否落在设计界面上：

- **precision 高（如 0.93）**：组装接触面位于设计界面，属**特异组装，为可信的正面结论**。
- **precision 低**：属非特异过黏，不应视为组装信号。

### CG 的跨变体组装强度排序须交叉检验

CG 的跨变体组装强度排序经常不可信。MARTINI 以 4 个重原子对应一个珠的粗粒化方式会：

- **欠稳定**特异堆积（大侧链 Leu/Ile/Val 的 knobs-into-holes、芳香 Phe/Tyr/Trp 堆叠）；
- **相对高估**小残基和泛疏水的泛化接触（Ala 密集的平界面可由泛化 LJ 作用形成）。

因此，界面接触少而强（芳香/大侧链、势阱深）的变体，CG 可能判为**不组装**；接触多而浅（Ala 多、footprint 大但单点作用弱）的变体，CG 可能判为**强组装**，排序甚至完全相反。

**判据：接触残基数量不等于结合强度，footprint 大小不等于结合自由能。** 结合强度以**原子级 PMF/自由能**为准。**CG 排序与原子级 PMF 矛盾时，以原子级结果为准**，CG 仅用于支持单体系的定性结论，即能否观测到特异组装，不用于跨变体强度排序。

### 与湿实验对接时的两条独立轴

- **表达量/表面展示（如 FACS）由插入 ΔG 决定**（逐螺旋、translocon topogenesis 门控）。单体插入但不组装时仍有信号；线性肽表位的抗体检测**无法区分是否组装**。
- **组装由界面互补性决定。**

两者没有因果关系。用 CG 组装解释表达量通常属于缺乏依据的事后解释：表达应以 ΔG 分析，组装应以界面/PMF 分析。检测三聚体本身需要 FRET/BRET、BN-PAGE、交联或分子亮度法，而非普通 FACS。

---

## 修改与报告

1. **修改 itp/mdp 后必须重新运行 `cg_preflight.py`**，确认 FATAL 全部消除，尤其不要重新引入 k≥5e5 的刚性键。
2. **组装强度结论不能仅依据 CG。** 若有原子级 US/PMF，应交叉检验；两者矛盾时以原子级为准，并在报告中将 CG 的偏差作为方法学结论说明。
3. `final_state` 与 `ever_trimer` 两个口径并列报告，不得只报告末帧。
