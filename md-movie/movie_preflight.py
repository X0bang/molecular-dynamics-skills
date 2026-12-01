#!/usr/bin/env python3
"""MD 轨迹制作动画前的检查。零依赖,仅使用 Python 3 标准库。

在渲染之前检查四项内容:取样密度是否足够、坐标是否 unwrapped 且沿链有序、
坐标能否写入 PDB 定宽字段、原子类型在帧间是否变化。
任何一项不满足,渲染结果都可能无法使用,或内容错误而不产生报错。

用法:
    movie_preflight.py traj.lammpstrj              # LAMMPS dump
    movie_preflight.py traj.xyz --ring             # xyz,闭环
    movie_preflight.py traj.lammpstrj --fps 25 --frames 80

退出码:0 = 可以渲染;1 = 有 FATAL(渲染结果错误或无法使用);2 = 只有 WARN。
"""
import argparse
import math
import os
import random
import sys

FATAL, WARN, INFO = "FATAL", "WARN", "INFO"
ICON = {FATAL: "✗ FATAL", WARN: "! WARN ", INFO: "· info "}

# 键长上限(以 bead 直径 sigma 为单位)。超过它只有两种可能:坐标被折回盒子了,
# 或者原子序不是沿链序。两者都会让画面上出现横穿整个结构的假键。
MAX_BOND = 1.6
# PDB 的坐标是定宽 %8.3f,写不下 |x| >= 9999 的数
PDB_COORD_LIMIT = 9999.0
# 相邻帧内部距离图的相关系数阈值。低于 SLIDESHOW 就不是动画,是独立构型在闪。
R_SMOOTH, R_CHOPPY, R_SLIDESHOW = 0.95, 0.80, 0.50


class Report:
    def __init__(self):
        self.items = []

    def add(self, level, msg, detail=""):
        self.items.append((level, msg, detail))

    def dump(self, quiet=False):
        order = {FATAL: 0, WARN: 1, INFO: 2}
        for lv, msg, detail in sorted(self.items, key=lambda x: order[x[0]]):
            if quiet and lv == INFO:
                continue
            print(f"{ICON[lv]}  {msg}")
            for line in (detail.splitlines() if detail else []):
                print(f"          {line}")
        n_f = sum(1 for lv, _, _ in self.items if lv == FATAL)
        n_w = sum(1 for lv, _, _ in self.items if lv == WARN)
        print()
        if n_f:
            print(f"{n_f} FATAL, {n_w} WARN:请先修复 FATAL")
            return 1
        if n_w:
            print(f"0 FATAL, {n_w} WARN:可以渲染,请先确认上述 WARN 项")
            return 2
        print("全部通过,可以渲染")
        return 0


# ---- 读轨迹 ------------------------------------------------------------------

def scan_lammps(path):
    """扫一遍拿总帧数与前两帧的 timestep(算 stride 用),不把坐标读进内存。"""
    n, steps = 0, []
    with open(path, "r", errors="replace") as fh:
        take = False
        for line in fh:
            if line.startswith("ITEM: TIMESTEP"):
                n += 1
                take = len(steps) < 2
                continue
            if take:
                try:
                    steps.append(int(line.split()[0]))
                except (ValueError, IndexError):
                    pass
                take = False
    return n, steps


def read_lammps(path, max_frames):
    """读前 max_frames 帧。返回 [(step, [(id,type,x,y,z), ...]), ...]。

    只按 `ITEM: ATOMS` 的列名取 id/type 与坐标。**优先 xu/yu/zu(unwrapped)**;
    只有 x/y/z 时照读,但会在下游被 wrap 检查抓出来。
    """
    frames = []
    with open(path, "r", errors="replace") as fh:
        step = None
        natoms = None
        cols = None
        buf = None
        for line in fh:
            if line.startswith("ITEM: TIMESTEP"):
                if buf is not None:
                    frames.append((step, buf))
                    if len(frames) >= max_frames:
                        return frames
                buf = None
                step = int(next(fh).split()[0])
            elif line.startswith("ITEM: NUMBER OF ATOMS"):
                natoms = int(next(fh).split()[0])
            elif line.startswith("ITEM: ATOMS"):
                names = line.split()[2:]
                idx = {nm: k for k, nm in enumerate(names)}
                xk = "xu" if "xu" in idx else "x"
                cols = (idx.get("id"), idx.get("type"),
                        idx[xk], idx[xk.replace("x", "y")], idx[xk.replace("x", "z")],
                        xk == "xu")
                buf = []
                for _ in range(natoms):
                    f = next(fh).split()
                    buf.append((int(f[cols[0]]) if cols[0] is not None else len(buf) + 1,
                                int(f[cols[1]]) if cols[1] is not None else 1,
                                float(f[cols[2]]), float(f[cols[3]]), float(f[cols[4]])))
        if buf is not None:
            frames.append((step, buf))
    return frames


def read_xyz(path, max_frames):
    frames = []
    with open(path, "r", errors="replace") as fh:
        while len(frames) < max_frames:
            head = fh.readline()
            if not head.strip():
                break
            n = int(head.split()[0])
            fh.readline()
            buf = []
            for i in range(n):
                f = fh.readline().split()
                buf.append((i + 1, 1, float(f[1]), float(f[2]), float(f[3])))
            frames.append((len(frames), buf))
    return frames


# ---- 几何(纯 python,没有 numpy) ---------------------------------------------

def bond_lengths(atoms, ring):
    out = []
    n = len(atoms)
    last = n if ring else n - 1
    for i in range(last):
        a, b = atoms[i], atoms[(i + 1) % n]
        out.append(math.dist(a[2:5], b[2:5]))
    return out


def radius_of_gyration(atoms):
    n = len(atoms)
    cx = sum(a[2] for a in atoms) / n
    cy = sum(a[3] for a in atoms) / n
    cz = sum(a[4] for a in atoms) / n
    return math.sqrt(sum((a[2] - cx) ** 2 + (a[3] - cy) ** 2 + (a[4] - cz) ** 2
                         for a in atoms) / n)


def pearson(u, v):
    n = len(u)
    mu, mv = sum(u) / n, sum(v) / n
    su = sum((x - mu) ** 2 for x in u)
    sv = sum((x - mv) ** 2 for x in v)
    if su <= 0 or sv <= 0:
        return 1.0
    cov = sum((u[i] - mu) * (v[i] - mv) for i in range(n))
    return cov / math.sqrt(su * sv)


def distance_map(atoms, pairs):
    """给定固定的 bead 对,返回它们的距离向量。

    为什么用**内部距离**而不是逐 bead 位移:距离对整体平移和转动天生免疫,
    不需要做 Kabsch 对齐(那要 SVD,纯标准库写起来又长又容易错)。
    整条链在盒子里飘或者慢慢转,不会被误判成"构象变了"。
    """
    return [math.dist(atoms[i][2:5], atoms[j][2:5]) for i, j in pairs]


def pick_pairs(n, count, seed=20260814):
    """挑一组固定的 bead 对,沿链间隔从近到远铺开。

    只取近邻对的话,链整体重排也看不出来(局部键角几乎不变);
    只取远端对的话,局部抖动又被埋掉。所以按间隔分层采样。
    """
    rng = random.Random(seed)
    pairs, seps = [], [max(2, n // 64), max(4, n // 16), max(8, n // 4), n // 2]
    per = max(1, count // len(seps))
    for s in seps:
        for _ in range(per):
            i = rng.randrange(n)
            pairs.append((i, (i + s) % n))
    return pairs


# ---- 各项检查 ----------------------------------------------------------------

def check_sampling(rep, n_frames, stride, fps, r_adj):
    secs = n_frames / fps if fps else 0
    rep.add(INFO, f"{n_frames} 帧,取样间隔 {stride} 步 → {fps} fps 下 {secs:.1f} 秒")

    if n_frames < 2:
        rep.add(FATAL, "少于 2 帧,无法制作动画")
        return
    if r_adj is None:
        return

    detail = (f"相邻帧内部距离图的相关系数 r = {r_adj:.3f}\n"
              f"(1.0 = 构象未变;0 = 完全重排。不受平移和转动影响)")
    if r_adj >= R_SMOOTH:
        rep.add(INFO, f"取样密度足够,画面连续 (r = {r_adj:.3f})", detail)
    elif r_adj >= R_CHOPPY:
        rep.add(INFO, f"画面略有跳动,可以使用 (r = {r_adj:.3f});如需更平滑,将 dump 加密一倍", detail)
    elif r_adj >= R_SLIDESHOW:
        rep.add(WARN, f"画面明显跳跃 (r = {r_adj:.3f}),取样偏稀", detail)
    else:
        rep.add(FATAL,
                f"相邻帧已去相关 (r = {r_adj:.3f}),不适合制作动画",
                detail + "\n连续播放时只呈现互不相关的构型。\n"
                         "应专门运行一段 dump 更密的短轨迹用于动画。")


def check_bonds(rep, frames, ring):
    worst, worst_k = 0.0, 0
    for k, (_, atoms) in enumerate(frames):
        b = bond_lengths(atoms, ring)
        if max(b) > worst:
            worst, worst_k = max(b), k
    rg = radius_of_gyration(frames[0][1])
    if worst > MAX_BOND:
        rep.add(FATAL,
                f"最大键长 {worst:.2f}(第 {worst_k} 帧),超过 {MAX_BOND}",
                "可能原因有两种,均不产生报错:\n"
                "  1. 坐标折回盒子(wrapped)。LAMMPS 应 dump `xu yu zu`,而非 `x y z`。\n"
                "  2. 原子序不是沿链序。渲染按沿链顺序连键,顺序错误时画面上会出现\n"
                "     横穿整个结构的假键,拓扑显示错误。\n"
                "  dump 时添加 `dump_modify <name> sort id`,并确认 atom id 为沿链序。")
    else:
        rep.add(INFO, f"键长上限 {worst:.2f} < {MAX_BOND},沿链有序且坐标未折叠 "
                      f"(R_g = {rg:.1f})")


def check_pdb_field(rep, frames):
    ext = max(max(abs(c) for c in a[2:5]) for _, atoms in frames for a in atoms)
    if ext >= PDB_COORD_LIMIT:
        rep.add(FATAL, f"坐标绝对值达到 {ext:.0f},无法写入 PDB 的定宽 %8.3f 字段",
                "渲染前按首帧质心居中(整条轨迹减去同一偏移,不可逐帧居中;\n"
                "逐帧居中会消除整体平移,使链看似固定在原地)。")
    else:
        rep.add(INFO, f"坐标绝对值上限 {ext:.1f},可写入 PDB 定宽字段")


def check_type_constancy(rep, frames):
    """原子类型在帧之间变不变 —— PyMOL 多状态载入的一个静默陷阱。"""
    sigs = {tuple(a[1] for a in atoms) for _, atoms in frames}
    if len(sigs) > 1:
        types = sorted({t for s in sigs for t in s})
        rep.add(WARN,
                f"原子类型逐帧变化(共 {len(sigs)} 种排布,类型 {types})",
                "写多状态 PDB 时不要将类型写入 element 列。若各 MODEL 的原子组成\n"
                "不一致,PyMOL 会按 discrete 载入对象,原子数变为各状态的并集\n"
                "(实测 601 帧 26 次类型变动,载入 1050 个原子而非 1000)。\n"
                "处理方法:element 列全部写同一符号,颜色逐帧用 cmd.color 修改。")
    else:
        rep.add(INFO, "原子类型全程不变,多状态 PDB 可直接按类型着色")


def check_cost(rep, n_frames, n_atoms, fps):
    # 实测基准:PyMOL ray 900x700、1000 个 bead、antialias 2、4 线程 ≈ 0.34 s/帧
    per = 0.34 * (n_atoms / 1000.0)
    procs = 8
    rep.add(INFO,
            f"渲染估计:{n_frames} 帧 × {per:.2f} s/帧 ÷ {procs} 进程 ≈ "
            f"{n_frames * per / procs / 60:.1f} 分钟",
            f"PNG 主素材约 {n_frames * 0.07:.0f} MB(900x700);"
            f"MP4 约 {n_frames * 0.015:.0f} MB")


# ---- main --------------------------------------------------------------------

def main(argv):
    ap = argparse.ArgumentParser(
        description="MD 轨迹的动画可行性检查(零依赖)",
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument("traj", help="LAMMPS dump(.lammpstrj)或 .xyz")
    ap.add_argument("--ring", action="store_true", help="闭合环(首尾成键)")
    ap.add_argument("--frames", type=int, default=60,
                    help="用于检查的起始帧数(默认 60)")
    ap.add_argument("--fps", type=int, default=25, help="预期播放帧率(默认 25)")
    ap.add_argument("--pairs", type=int, default=240,
                    help="去相关检查使用的 bead 对数量(默认 240)")
    ap.add_argument("--quiet", action="store_true", help="只报告 FATAL 和 WARN")
    a = ap.parse_args(argv[1:])

    if not os.path.exists(a.traj):
        print(f"找不到文件: {a.traj}", file=sys.stderr)
        return 1

    rep = Report()
    is_xyz = a.traj.endswith(".xyz")
    if is_xyz:
        frames = read_xyz(a.traj, a.frames)
        n_total, stride = len(frames), 1
    else:
        n_total, steps = scan_lammps(a.traj)
        stride = (steps[1] - steps[0]) if len(steps) >= 2 else 0
        frames = read_lammps(a.traj, a.frames)

    if not frames:
        print(f"未能从 {a.traj} 读取任何帧", file=sys.stderr)
        return 1

    n_atoms = len(frames[0][1])
    print(f"\n{a.traj}  —  {n_total} 帧 × {n_atoms} 个 bead"
          f"{'(闭环)' if a.ring else ''}\n")

    # 相邻帧去相关:用固定 bead 对的内部距离,平移转动免疫
    r_adj = None
    if len(frames) >= 2:
        pairs = pick_pairs(n_atoms, a.pairs)
        maps = [distance_map(atoms, pairs) for _, atoms in frames]
        rs = [pearson(maps[k], maps[k + 1]) for k in range(len(maps) - 1)]
        r_adj = sum(rs) / len(rs)

    check_sampling(rep, n_total, stride, a.fps, r_adj)
    check_bonds(rep, frames, a.ring)
    check_pdb_field(rep, frames)
    check_type_constancy(rep, frames)
    check_cost(rep, n_total, n_atoms, a.fps)
    return rep.dump(a.quiet)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
