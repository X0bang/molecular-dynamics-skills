# molecular-dynamics-skills

**English** | [简体中文](README.zh-CN.md)

A collection of Claude Code skills for molecular dynamics (MD) workflows.

The skill documents (`SKILL.md`) and script output are in Chinese.

## Skills

| Skill | Description |
|---|---|
| [`md-structure-check`](md-structure-check/) | Validates protein structures before MD setup and classifies each problem by whether it can be corrected during simulation. |
| [`cg-md`](cg-md/) | Workflow for MARTINI 3 coarse-grained self-assembly simulations, covering common errors and the interpretation of results. CG rankings of assembly strength are unreliable and require cross-validation against atomistic PMFs. Includes the pre-build check `cg_preflight.py`. |
| [`md-movie`](md-movie/) | Renders MD trajectories to MP4 or GIF with headless PyMOL; no GPU is required. Documents rendering errors that produce no warning, and the limits of what an animation can support as evidence. Includes `movie_preflight.py`, which tests whether a trajectory is sampled densely enough for animation. |

All bundled scripts use only the Python 3 standard library.

## Installation

Claude Code loads personal skills from `~/.claude/skills/<name>/SKILL.md` and follows symbolic links. Clone the repository to any location and link the required skills:

```bash
git clone git@github.com:X0bang/molecular-dynamics-skills.git ~/molecular-dynamics-skills
mkdir -p ~/.claude/skills
ln -s ~/molecular-dynamics-skills/md-structure-check ~/.claude/skills/md-structure-check
```

A linked skill can be invoked by name in any project, for example `/md-structure-check`. Claude also selects it automatically when a request matches its description.

To update an installation:

```bash
cd ~/molecular-dynamics-skills && git pull
```

> **Note:** If `~/.claude/skills/` did not exist when Claude Code was started, restart Claude Code after creating it. Once the directory exists, added or removed skills are detected without a restart.

## Command-line use

The scripts can be run without installing the skills:

```bash
python3 ~/molecular-dynamics-skills/md-structure-check/check_structure.py protein.pdb --membrane
```

`check_structure.py` returns the following exit codes, which can be used in automated pipelines:

| Code | Meaning |
|---|---|
| `0` | No blocking problems |
| `1` | Tier A problems |
| `2` | Tier C problems |
| `3` | Tier A and tier C problems |

## Design principles

**No external dependencies.** numpy and conda environments are not always available on clusters, login nodes or shared machines. All scripts therefore rely on the Python 3 standard library alone.

**Classification by severity.** Structure validation tools often report all problems in a single list, which obscures the critical ones. The scripts in this repository separate problems that MD can resolve from those it cannot. The latter must be corrected before simulation.
