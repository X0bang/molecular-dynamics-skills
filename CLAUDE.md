# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## 这是什么

分子动力学(MD)工作流用的 Claude Code skills 集合(上游仓库 `X0bang/molecular-dynamics-skills`)。每个顶层目录是一个独立的 skill:一份 `SKILL.md` 加一个检查脚本,目录之间没有共享代码。

| 目录 | 脚本 | 用途 |
|---|---|---|
| `md-structure-check/` | `check_structure.py` | 建库前检查蛋白结构(PDB/GRO) |
| `cg-md/` | `cg_preflight.py` | MARTINI 3 粗粒化组装:检查 `.itp` / `.mdp` |
| `md-movie/` | `movie_preflight.py` | 轨迹渲染成动画前的检查(LAMMPS dump / xyz) |

`SKILL.md`、注释、脚本输出都用中文,新内容保持一致。README 是双语的:`README.md`(英文,默认)与 `README.zh-CN.md`(中文),顶部互链,改一份要同步另一份。

文风:中英文均采用正式、克制的技术文档语气,不用口语("避坑""白烧""修不好"之类)、emoji、对比式口号或过多的加粗与破折号。

## 命令

没有构建步骤,没有测试套件,也没有 lint 配置。脚本直接用 `python3` 跑:

```bash
python3 md-structure-check/check_structure.py a.pdb [b.pdb ...] [--membrane] [--normal z] [--memb-half 20] [--quiet]
python3 cg-md/cg_preflight.py PROA_0.itp prod.mdp
python3 md-movie/movie_preflight.py traj.lammpstrj [--ring] [--fps 25] [--frames 60] [--pairs 240] [--quiet]
```

仓库里没有样例输入文件。改完脚本要自己造小的输入(如两行的 `.mdp`、几帧的 `.xyz`)验证,并检查 `$?`。

skill 通过符号链接安装,改动实时生效:`ln -s <repo>/<skill> ~/.claude/skills/<skill>`。如果 `~/.claude/skills/` 在 Claude Code 启动时还不存在,新建后需要重启。

## 硬性约束

- **零依赖。** 所有脚本只用 python3 标准库,不引入 numpy/Biopython/MDAnalysis —— 它们要能在集群登录节点上裸跑。向量运算手写(`check_structure.py` 里有 `sub/cross/det3/dihedral/principal_axis` 等)。因为这条,`movie_preflight.py` 用内部距离图而不是 Kabsch 对齐来判断帧间相关性。
- **按严重程度分级。** 每条发现必须归级,核心是区分 MD 能够修复与无法修复的问题。
- **误报和静默漏检同样是 bug。** 脚本里大量代码是为了这两点,简化之前先读旁边的注释。
- **"没东西可检"不等于"通过"。** `check_structure.py` 解析不出任何结构时返回 2,而不是 0。

## 退出码:三个脚本各不相同

| 脚本 | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| `check_structure.py` | 无 A/C 级 FAIL | 有 A 级 | 有 C 级(含文件不存在、解析失败) | A 和 C 都有 |
| `cg_preflight.py` | 无 FATAL(WARN 也算 0;无参数时打印帮助并返回 0) | 有 FATAL | – | – |
| `movie_preflight.py` | 全部通过 | 有 FATAL(含文件不存在) | 只有 WARN | – |

改动退出码时,要同步脚本 docstring、对应 `SKILL.md` 和两份 README。

## `check_structure.py` 架构

流程:`Structure(path)`(解析 + 分组)→ 各 `check_*(st, rep)` 往 `Report` 里 `add(tier, status, title, detail)` → `print_report` → 汇总退出码。新增检查 = 写一个 `check_*` 函数,再在 `main()` 里调用。

- `tier`:A 拓扑错误(手性、顺式肽键、缺原子、穿环)、B 极小化可修、C 文件格式、D 膜蛋白(需 `--membrane`)、E 多文件横向一致性。`status`:`FAIL`/`WARN`/`PASS`。只有 A/C 的 FAIL 影响退出码;E 级 FAIL 计入 A。
- E 级不走 `Report`,由 `check_consistency(structures, ...)` 在所有文件处理完后单独跑。
- D 级的事实全部以 `PASS` 发出,但脚本不判断对错;`--quiet` 特意保留它们不隐藏。
- `check_format` 只对 PDB 生效;`check_integrity` 对 pdb 和 gro 都跑。

容易改坏的地方(都集中在 `Structure._group` 及其附近):

- **链标识 = chain ID + segid**,统一走 `chain_key()`,分组和重复原子检测必须用同一套,否则 CHARMM 风格文件的多条链会被静默合并。
- **`.gro` 没有链信息**,按 CA–CA > 4.2 Å 几何切链(CHARMM-GUI 的 gro 跨链连续编号,残基号跳变不可靠)。
- `lost_atoms` 是守恒检查:进入分组的重原子数必须等于分组后的数量。
- 残基/原子名先经 `ALIASES`/`ATOM_ALIASES` 归一化,但**电荷必须用原始残基名**(`res_charge`),否则丢质子化态(HSP 会变成 0)。
- 脂质在 PDB 里会被截断成 3 字符(POPC→`POP`),`SKIP` 里两种形式都要有;氘(D)要像氢一样滤掉。

## `SKILL.md` 约定

- frontmatter:`name`(与目录同名)、`description`(中文,写清触发场景)、`allowed-tools`(脚本路径用 `${CLAUDE_SKILL_DIR}`)。
- 正文重点是结果解读与常见错误,而不只是脚本用法。阈值和判据同时写在脚本和 `SKILL.md` 里(如 `movie_preflight.py` 的 `R_SMOOTH/R_CHOPPY/R_SLIDESHOW`、`MAX_BOND` 与 md-movie 的表格;cg-md 的 dt ≤ 8 fs、k ≥ 5e5),改一处要改两处。
- 新增 skill 时,要在两份 README 的表格里各加一行。

`cg-md/SKILL.md` 里提到的 `fix_stiff_bonds.py`、`01_martinize/dssp_ss.py` 等属于作者的研究项目,不在本仓库里。
