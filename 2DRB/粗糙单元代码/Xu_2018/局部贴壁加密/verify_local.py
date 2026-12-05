"""Xu 局部贴壁两层网格的本机回归。短测输出均放在临时目录，不保留 CPU 临时算例。"""

from __future__ import annotations

import csv
import hashlib
import math
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
XU = HERE.parent
PARENT = XU / "2DRBXu2018Openacc.F90"
LOCAL = HERE / "2DRBXu2018OpenaccLocalRefine.F90"
ARCHIVES = (
    "S4_Ra1p5e8_N480_2L_T700_20261122",
    "S4_Ra1p5e8_N640_2L_T700_20261122",
    "S8_Ra1p5e8_N480_2L_T700_20261122",
    "S12_Ra1p5e8_N600_2L_T700_20261122",
)
PARENT_SHA = "8dfcacffe958c2a55f831a7e7a35b5060664914ece40d732ec8d6bbaf4e771f4"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(compiler: str, root: Path, source: Path) -> Path:
    root.mkdir()
    shutil.copy2(source, root / "solver.F90")
    flags = [compiler, "-cpp", "-ffree-line-length-none"]
    subprocess.run(flags + ["-fsyntax-only", "solver.F90"], cwd=root, check=True)
    exe = root / "solver.exe"
    subprocess.run(
        flags + ["-O2", "-fcheck=bounds", "solver.F90", "-o", str(exe)],
        cwd=root, check=True,
    )
    return exe


def nml(**params) -> str:
    def literal(value):
        if isinstance(value, bool):
            return ".true." if value else ".false."
        if isinstance(value, str):
            return "'" + value.replace("'", "''") + "'"
        return str(value)
    return "&benchmark\n" + "".join(
        f"  {key}={literal(value)},\n" for key, value in params.items()
    ) + "/\n"


def config(path: Path) -> dict[str, str]:
    result = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            result[k.strip()] = v.strip()
    return result


def history(path: Path) -> list[dict[str, float]]:
    with path.open(newline="", encoding="utf-8") as f:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
    assert rows
    assert all(math.isfinite(v) for row in rows for v in row.values())
    assert all(a["fine_step"] < b["fine_step"] for a, b in zip(rows, rows[1:]))
    return rows


def run(exe: Path, folder: Path, text: str, end: int, reject_old: bool = False):
    folder.mkdir()
    (folder / "case.nml").write_text(text, encoding="utf-8")
    p = subprocess.run([str(exe), "case.nml"], cwd=folder, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if reject_old:
        assert p.returncode != 0 and "Checkpoint geometry, scheme or units differ." in p.stdout
        return None
    if p.returncode != 0:
        raise RuntimeError(f"{folder.name} failed:\n{p.stdout}")
    assert f"Completed synchronized fine step {end}" in p.stdout
    match = re.search(r"Max wall-link residual \(flow, thermal\):\s+(\S+)\s+(\S+)", p.stdout)
    assert match and max(map(float, match.groups())) <= 1e-12
    files = list(folder.glob("xu2018_timeseries*.csv"))
    assert len(files) == 1
    values = history(files[0])
    assert int(values[-1]["fine_step"]) == end
    cfg_file = next(folder.glob("xu2018_config*.txt"))
    return config(cfg_file), values, files[0]


def flux_from_field(folder: Path, cfg: dict[str, str], rows: list[dict[str, float]]) -> None:
    """从独立导出的最终宏观场重算 0.50H/0.40H 两条水平线的 Nu。"""
    data = np.loadtxt(folder / "xu2018_field.csv", delimiter=",", skiprows=1)
    n = int(cfg["ny"])
    kappa = float(cfg["kappa_fine"])
    u_ff = float(cfg["Mach_ff"]) / math.sqrt(3)
    box = [int(v) for v in cfg["level_0_activeBox"].split()]
    central = [int(v) for v in cfg["level_0_centralY"].split()]
    xlow, xhigh = box[0] + 1.5, box[1] - 0.5

    for fraction, column in ((0.50, "Nu_mid"), (0.40, "Nu_check")):
        plane = n * fraction
        assert central[0] + 1.5 <= plane < central[1] - 0.5
        width_total = heat = 0.0
        for lev, s in ((0, 2), (1, 1)):
            j = s * math.floor((plane - 0.5) / s)
            alpha = (plane - j - 0.5) / s
            ys = (j-s, j, j+s, j+2*s)
            selected = data[data[:, 0] == lev]
            yy = np.rint(selected[:, 2] * n - 0.5).astype(int)
            selected = selected[np.isin(yy, ys)]
            lookup = {
                (round(r[1]*n-0.5), round(r[2]*n-0.5)): (r[8]+0.5, r[7]*u_ff)
                for r in selected
            }
            for ix in range(0, n, s):
                xa, xb = ix + 0.5 - 0.5*s, ix + 0.5 + 0.5*s
                coarse_width = max(0.0, min(xb, xhigh) - max(xa, xlow))
                width = coarse_width if lev == 0 else s - coarse_width
                if width <= 0:
                    continue
                values = [lookup[ix, iy] for iy in ys]
                t = [v[0] for v in values]
                a = values[1][1]*t[1]/kappa - (t[2]-t[0])/(2*s)
                b = values[2][1]*t[2]/kappa - (t[3]-t[1])/(2*s)
                heat += width*n*((1-alpha)*a+alpha*b)
                width_total += width
        assert width_total == n
        independent = heat/width_total
        error = abs(independent-rows[-1][column])
        assert error < 1e-8, (column, independent, rows[-1][column])
        print(f"field recheck {column}: width={width_total:g}, "
              f"value={independent:.12g}, abs_error={error:.3e}", flush=True)


def main() -> None:
    compiler = shutil.which("gfortran")
    if compiler is None:
        raise RuntimeError("未找到 gfortran")
    assert sha(PARENT) == PARENT_SHA
    local_sha = sha(LOCAL)
    with tempfile.TemporaryDirectory(prefix="xu_local_validation_") as tmp:
        root = Path(tmp)
        assert str(root).isascii()
        new = build(compiler, root/"local", LOCAL)
        old = build(compiler, root/"old", PARENT)
        print("syntax and gfortran CPU builds passed", flush=True)

        def actual_case(name: str):
            case = XU/"p100"/name
            inputs = case/"source"
            manifest = {q.split(maxsplit=1)[1].strip(): q.split()[0]
                        for q in (inputs/"input.sha256").read_text().splitlines()}
            assert manifest[PARENT.name] == PARENT_SHA
            assert manifest["short.nml"] == sha(inputs/"short.nml")
            text = (inputs/"short.nml").read_text(encoding="utf-8")
            field = "S4_Ra1p5e8_N640" in name
            if field:
                text = text.replace("/\n", "  writeField=.true.,\n/\n")
            folder = root/name
            cfg, rows, _ = run(new, folder, text, 512)
            orig = config(case/"results/xu2018_config.txt")
            for key in ("ny", "finsPerPlate", "fineLayerCells", "roughWidthCells", "roughHeightCells",
                        "gapCells", "sideGapCells", "fluidAreaFineCells", "wall_links_hot_cold_insulated"):
                assert cfg[key] == orig[key], (name, key, cfg[key], orig[key])
            # P100 的 nvfortran 与本机 gfortran 可能在最后几位有浮点舍入差。
            for key in ("Rayleigh_actual", "Prandtl_actual", "nu_fine", "kappa_fine", "gBeta_fine"):
                assert math.isclose(float(cfg[key]), float(orig[key]), rel_tol=5e-14), (
                    name, key, cfg[key], orig[key]
                )
            levels = [cfg[f"level_{i}_stride_nodes_tauF_tauT_ownedArea"].split()
                      for i in range(2)]
            assert sum(float(v[4]) for v in levels) == float(cfg["fluidAreaFineCells"])
            if field:
                flux_from_field(folder, cfg, rows)
            last = rows[-1]
            print(f"{name}: 512 steps, tff={last['t_ff']:.8f}, "
                  f"grooves={cfg['level_0_nCoarseGrooves']}, nodes={levels[0][1]}/{levels[1][1]}, "
                  f"Nu_mid={last['Nu_mid']:.9f}, Nu_check={last['Nu_check']:.9f}, "
                  f"Nu_hot={last['Nu_hot']:.9f}, Nu_cold={last['Nu_cold']:.9f}, "
                  f"maxMach={max(row['maxMach'] for row in rows):.6g}, "
                  f"max|rho-1|={max(abs(row['mean_rho_minus_one']) for row in rows):.3e}, "
                  f"T=[{min(row['Tmin'] for row in rows):.6g},{max(row['Tmax'] for row in rows):.6g}]",
                  flush=True)

        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(actual_case, ARCHIVES))

        common = dict(ny=80, finsPerPlate=0, Rayleigh=1.5e8, Prandtl=1,
                      Mach=0.08, enableBuoyancy=False, hydrostaticStart=False,
                      temperaturePerturbation=0, stopAfterSteps=256, sampleEverySteps=64,
                      checkpointEveryFf=0)
        for nl in (1, 2):
            _, rows, _ = run(new, root/f"conduction_{nl}L", nml(nGridLevels=nl, **common), 256)
            error = max(abs(row[k]-1) for row in rows
                        for k in ("Nu_mid", "Nu_check", "Nu_hot", "Nu_cold"))
            assert error < 1e-9
            print(f"smooth pure conduction {nl}L: max |Nu-1|={error:.3e}", flush=True)

        uniform = dict(ny=80, finsPerPlate=4, nGridLevels=1, Rayleigh=1.5e8, Prandtl=1,
                       Mach=0.08, stopAfterSteps=128, sampleEverySteps=32, checkpointEveryFf=100)
        _, _, lhs = run(old, root/"old_uniform", nml(**uniform), 128)
        _, _, rhs = run(new, root/"new_uniform", nml(**uniform), 128)
        assert lhs.read_bytes() == rhs.read_bytes(), "Uniform-grid histories changed"
        print("S4 N80 uniform histories: byte-identical to parent", flush=True)
        rejection = dict(uniform, stopAfterSteps=256,
                         restartFile=str(root/"old_uniform/xu2018_step128.bin"))
        run(new, root/"reject_old_checkpoint", nml(**rejection), 256, reject_old=True)
        print("old checkpoint rejected by new version tag", flush=True)

        restart = dict(ny=160, finsPerPlate=4, nGridLevels=2, Rayleigh=1.5e8, Prandtl=1,
                       Mach=0.08, stopAfterSteps=128, sampleEverySteps=32, checkpointEveryFf=100)
        _, r_full, _ = run(new, root/"full", nml(**restart), 128)
        run(new, root/"first", nml(**dict(restart, stopAfterSteps=64)), 64)
        _, r_restart, _ = run(new, root/"resume", nml(**dict(restart,
            restartFile=str(root/"first/xu2018_step64.bin"))), 128)
        assert sha(root/"full/xu2018_step128.bin") == sha(root/"resume/xu2018_step128.bin")
        assert r_full[-1] == r_restart[-1]
        print("S4 N160 local 2L: continuous and split terminal checkpoint/history byte-identical", flush=True)

    assert sha(PARENT) == PARENT_SHA and sha(LOCAL) == local_sha
    print(f"parent unchanged: {PARENT_SHA}\nlocal SHA-256: {local_sha}", flush=True)


if __name__ == "__main__":
    main()
