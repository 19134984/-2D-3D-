"""对一个工况的同步时间序列作带时间权重的分块平均。只使用 Python 标准库。"""
import argparse
import csv
from bisect import bisect_left, bisect_right
from math import isclose, isfinite, sqrt
from pathlib import Path
from statistics import stdev


def read_settings(path):
    with path.open(encoding="utf-8-sig") as stream:
        return dict(line.strip().split("=", 1) for line in stream if "=" in line)


def read_segment(path):
    settings_path = path.with_name(path.stem.replace("timeseries", "config") + ".txt")
    cfg = read_settings(settings_path)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        data = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
    first = int(cfg["firstStep"])
    if not data or data[0]["fine_step"] != first:
        raise ValueError(f"{path}: missing initial or restart sample")
    cadence = int(cfg["sampleEverySteps"])
    ckpt = int(cfg["checkpointEverySteps"])
    previous = first
    for i, row in enumerate(data):
        step = int(row["fine_step"])
        if not all(isfinite(v) for v in row.values()) or step != row["fine_step"]:
            raise ValueError(f"{path}: invalid sample at {step}")
        if not isclose(row["t_ff"], step * float(cfg["dt_fine_over_tff"]), rel_tol=1e-12):
            raise ValueError(f"{path}: inconsistent physical time at {step}")
        if i:
            next_sample = (previous // cadence + 1) * cadence
            if ckpt:
                next_sample = min(next_sample, (previous // ckpt + 1) * ckpt)
            if step != min(next_sample, int(cfg["lastStep"])) or step <= previous:
                raise ValueError(f"{path}: gap or repeated step after {previous}")
        previous = step
    return cfg, data


def same_case(first, second):
    keys = ("caseIndex", "nx", "ny", "nGridLevels", "fineLayerCells", "periodicX", "enableBuoyancy", "Thot_Tcold")
    scales = ("Rayleigh_actual", "Prandtl_actual", "Mach_ff", "dt_fine_over_tff")
    return (all(first[k].split() == second[k].split() for k in keys) and
            all(isclose(float(first[k]), float(second[k]), rel_tol=1e-12) for k in scales))


def load_history(paths):
    segments = sorted((read_segment(p) for p in paths), key=lambda item: item[1][0]["fine_step"])
    cfg, data = segments[0]
    for other_cfg, extra in segments[1:]:
        if not same_case(other_cfg, cfg):
            raise ValueError("Input histories describe different cases or physical units.")
        start = extra[0]["fine_step"]
        index = bisect_left([r["fine_step"] for r in data], start)
        if not other_cfg["restartFile"] or index == len(data) or data[index]["fine_step"] != start:
            raise ValueError("A restart must join at a checkpoint present in both histories.")
        if any(not isclose(v, data[index][key], abs_tol=1e-11, rel_tol=1e-11) for key, v in extra[0].items()):
            raise ValueError("The two states at the checkpoint disagree.")
        data = data[:index] + extra  # 续算端覆盖同一检查点之后的旧分支。
    return cfg, data


def window_mean(times, values, begin, end):
    def interpolate(t):
        i = bisect_left(times, t)
        if i < len(times) and times[i] == t:
            return values[i]
        w = (t - times[i - 1]) / (times[i] - times[i - 1])
        return values[i - 1] + w * (values[i] - values[i - 1])

    left = bisect_right(times, begin)
    right = bisect_left(times, end)
    xs = [begin] + times[left:right] + [end]
    ys = [interpolate(begin)] + values[left:right] + [interpolate(end)]
    return sum((x2 - x1) * (y1 + y2) / 2 for x1, x2, y1, y2 in zip(xs, xs[1:], ys, ys[1:])) / (end - begin)


def summarize(cfg, rows, start, end, blocks):
    times = [row["t_ff"] for row in rows]
    if end is None:
        end = times[-1]
    if not (times[0] <= start < end <= times[-1]) or blocks < 2:
        raise ValueError("Use an observed time window and at least two blocks.")
    edges = [start + (end - start) * i / blocks for i in range(blocks)] + [end]
    for a, b in zip(edges, edges[1:]):
        if bisect_left(times, b) <= bisect_left(times, a):
            raise ValueError("Too few measured samples per block.")
    metrics = {}
    for key in ("Nu_mid", "Nu_check", "Nu_hot", "Nu_cold", "KE_ff", "mean_T"):
        metrics[key] = window_mean(times, [r[key] for r in rows], start, end)
    mid = [r["Nu_mid"] for r in rows]
    means = [window_mean(times, mid, a, b) for a, b in zip(edges, edges[1:])]
    halfway = (start + end) / 2
    early = window_mean(times, mid, start, halfway)
    late = window_mean(times, mid, halfway, end)
    config_ra, config_pr = float(cfg["Rayleigh_actual"]), float(cfg["Prandtl_actual"])
    eligible = (cfg["periodicX"] == "F" and cfg["enableBuoyancy"] == "T" and
                isclose(config_ra, 1e8, rel_tol=1e-12) and isclose(config_pr, 1.0, rel_tol=1e-12))
    reference = float(cfg["Nu_DNS_at_Ra1e8_Pr1"])
    scale = abs(metrics["Nu_mid"])
    result = dict(caseIndex=int(cfg["caseIndex"]), ny=int(cfg["ny"]), nGridLevels=int(cfg["nGridLevels"]),
                  width_over_H=int(cfg["roughWidthCells"])/int(cfg["ny"]),
                  height_over_H=int(cfg["roughHeightCells"])/int(cfg["ny"]), Ra=config_ra, Pr=config_pr,
                  start_tff=start, end_tff=end, blocks=blocks, **metrics)
    result.update(block_SE=stdev(means) / sqrt(blocks), first_half=early, second_half=late,
                  half_difference_pct=100 * abs(early-late) / scale if scale else None,
                  hot_cold_difference_pct=100 * abs(metrics["Nu_hot"]-metrics["Nu_cold"]) / scale if scale else None,
                  section_difference_pct=100 * abs(metrics["Nu_mid"]-metrics["Nu_check"]) / scale if scale else None,
                  Nu_DNS=reference if eligible else None,
                  DNS_difference_pct=100 * abs(metrics["Nu_mid"]-reference) / reference if eligible else None)
    result.update({f"Nu_mid_block_{i}": value for i, value in enumerate(means, 1)})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("histories", type=Path, nargs="+")
    parser.add_argument("--start", required=True, type=float, help="已选统计起点，以自由落体时间计")
    parser.add_argument("--end", type=float, help="默认取所给时间序列的最后一个样本")
    parser.add_argument("--blocks", type=int, default=8)
    parser.add_argument("--output", type=Path, default=Path("shishkina2011_results.csv"))
    args = parser.parse_args()
    cfg, data = load_history(args.histories)
    result = summarize(cfg, data, args.start, args.end, args.blocks)
    with args.output.open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=result)
        writer.writeheader()
        writer.writerow(result)
    print(f"Nu_mid = {result['Nu_mid']:.8g}, block SE = {result['block_SE']:.3g}; {args.output}")


if __name__ == "__main__":
    main()
