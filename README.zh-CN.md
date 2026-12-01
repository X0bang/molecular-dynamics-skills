# molecular-dynamics-skills

[English](README.md) | **简体中文**

面向分子动力学（MD）工作流的 Claude Code skills。

`SKILL.md` 文档与脚本输出均为中文。

## Skills 列表

| Skill | 说明 |
|---|---|
| [`md-structure-check`](md-structure-check/) | 在 MD 建模前检查蛋白质结构，并按问题能否在模拟过程中修复进行分级。 |
| [`cg-md`](cg-md/) | MARTINI 3 粗粒化自发组装模拟的工作流，包括常见错误与结果解读。粗粒化模型给出的组装强度排序不可靠，须与原子级 PMF 交叉验证。附建库前检查脚本 `cg_preflight.py`。 |
| [`md-movie`](md-movie/) | 使用无头 PyMOL 将 MD 轨迹渲染为 MP4 或 GIF，无需 GPU。文档说明了不产生报错的渲染错误，以及动画作为证据的适用范围。附检查脚本 `movie_preflight.py`，用于判断轨迹的取样密度是否满足动画要求。 |

所有脚本仅使用 Python 3 标准库。

## 安装

Claude Code 从 `~/.claude/skills/<名称>/SKILL.md` 加载个人 skill，并支持符号链接。将仓库克隆至任意位置，再链接所需的 skill：

```bash
git clone git@github.com:X0bang/molecular-dynamics-skills.git ~/molecular-dynamics-skills
mkdir -p ~/.claude/skills
ln -s ~/molecular-dynamics-skills/md-structure-check ~/.claude/skills/md-structure-check
```

链接后可在任意项目中按名称调用，例如 `/md-structure-check`；当请求内容与 skill 的描述相符时，Claude 也会自动选用。

更新方式：

```bash
cd ~/molecular-dynamics-skills && git pull
```

> **注意：** 若 Claude Code 启动时 `~/.claude/skills/` 尚不存在，创建该目录后需重启 Claude Code。目录已存在时，新增或删除 skill 无需重启即可生效。

## 命令行使用

脚本可独立运行，无需安装 skill：

```bash
python3 ~/molecular-dynamics-skills/md-structure-check/check_structure.py protein.pdb --membrane
```

`check_structure.py` 的退出码如下，可用于自动化流水线：

| 退出码 | 含义 |
|---|---|
| `0` | 无阻塞性问题 |
| `1` | 存在 A 级问题 |
| `2` | 存在 C 级问题 |
| `3` | 同时存在 A 级与 C 级问题 |

## 设计原则

**无外部依赖。** 集群、登录节点和共享主机上未必具备 numpy 或 conda 环境，因此所有脚本仅依赖 Python 3 标准库。

**按严重程度分级。** 结构检查工具通常将所有问题列于同一清单，关键问题难以辨识。本仓库的脚本区分 MD 能够修复与无法修复的问题，后者必须在模拟前处理。
