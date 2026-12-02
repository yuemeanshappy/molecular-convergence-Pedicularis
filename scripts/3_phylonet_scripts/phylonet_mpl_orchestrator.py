#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from dataclasses import dataclass
from multiprocessing import Pool
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

# ----------------------------
# Small helpers
# ----------------------------

def die(msg: str, code: int = 2) -> None:
    print(f"[ERROR] {msg}", file=sys.stderr)
    sys.exit(code)

def read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except Exception as e:
        die(f"Failed reading JSON config {path}: {e}")

def canonical_json_bytes(obj: dict) -> bytes:
    # Stable serialization to make a stable hash
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")

def short_hash(obj: dict, n: int = 8) -> str:
    h = hashlib.sha256(canonical_json_bytes(obj)).hexdigest()
    return h[:n]

def ensure_exists(p: Path, what: str) -> None:
    if not p.exists():
        die(f"{what} not found: {p}")

# ----------------------------
# Parsing gene trees (labels)
# ----------------------------

def extract_taxon_labels(newick: str) -> Set[str]:
    pat = re.compile(r'(?:(?<=\()|(?<=,))([A-Za-z][^:(),;\s]+)\s*:')  # tips before ':'
    return set(pat.findall(newick))

def _looks_like_exponent_token(x: str) -> bool:
    return bool(re.fullmatch(r'[eE][+-]?\d+', x))

def is_real_label(x: str) -> bool:
    return (not _looks_like_exponent_token(x)) and bool(re.search(r'[A-Za-z]', x))

def get_species_from_label(label: str) -> str:
    parts = label.split("_")
    return "_".join(parts[:2]) if len(parts) >= 2 else label

def build_species_to_alleles_map(all_labels: Set[str]) -> Dict[str, Set[str]]:
    spmap: Dict[str, Set[str]] = {}
    for label in sorted(all_labels):
        sp = get_species_from_label(label)
        spmap.setdefault(sp, set()).add(label)
    return spmap

def format_species_mapping(species_map: Dict[str, Set[str]]) -> str:
    chunks = []
    for species, alleles in sorted(species_map.items()):
        chunks.append(f"{species}: " + ",".join(sorted(alleles)))
    return "<" + "; ".join(chunks) + ">"

def parse_multitree_file(nw_file: Path) -> Tuple[Dict[str, str], Set[str], List[str]]:
    raw = nw_file.read_text()
    chunks = [c.strip() for c in raw.split(";") if c.strip()]

    id2nw: Dict[str, str] = {}
    all_labels: Set[str] = set()
    tids: List[str] = []

    for i, chunk in enumerate(chunks, 1):
        nw = chunk + (";" if not chunk.endswith(";") else "")
        tid = f"gt{i:06d}"
        id2nw[tid] = nw
        labs = {x for x in extract_taxon_labels(nw) if is_real_label(x)}
        all_labels.update(labs)
        tids.append(tid)

    return id2nw, all_labels, tids

# ----------------------------
# Run directory derivation
# ----------------------------

@dataclass
class RunPaths:
    project_root: Path
    nwk_path: Path
    out_base: Path      # directory for this run_id
    run_id: str

def resolve_paths(cfg: dict) -> RunPaths:
    project_root = Path(cfg["project_root"]).resolve()
    nwk = Path(cfg["multitree_file"])
    if not nwk.is_absolute():
        nwk = (project_root / nwk).resolve()

    results_root = project_root / cfg["results_root"]

    mpl = cfg["mpl"]
    ks = cfg["max_reticulations"]
    kmin, kmax = min(ks), max(ks)

    dataset_id = nwk.stem
    b = mpl.get("bootstrap_threshold", None)
    btag = f"b{b}" if b is not None else "bNone"
    pl = mpl["threads"]
    x = mpl["runs_per_task"]
    n = mpl["networks_to_keep"]

    h = short_hash(cfg, n=8)

    run_id = f"{dataset_id}__mpl__k{kmin}-{kmax}__{btag}__pl{pl}__x{x}__n{n}__h{h}"
    out_base = (results_root / run_id).resolve()

    return RunPaths(project_root, nwk, out_base, run_id)

def write_next_steps(out_base: Path, lines: List[str]) -> None:
    (out_base / "NEXT_STEPS.txt").write_text("\n".join(lines) + "\n")

# ----------------------------
# Template writing
# ----------------------------

def write_metadata(out_base: Path, spmap: Dict[str, Set[str]], mapping_inline: str) -> None:
    meta = out_base / "metadata"
    meta.mkdir(parents=True, exist_ok=True)
    (meta / "species_mapping_inline.txt").write_text(mapping_inline + "\n")
    with open(meta / "species_mapping_table.tsv", "w") as f:
        f.write("Species\tAlleles\tCount\n")
        for sp, alleles in sorted(spmap.items()):
            f.write(f"{sp}\t{','.join(sorted(alleles))}\t{len(alleles)}\n")

def write_nexus_template(
    out_path: Path,
    tree_ids: List[str],
    tree_dict: Dict[str, str],
    mapping_inline: str,
    max_retic: int,
    mpl_cfg: dict
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)

    write_nexus_out = bool(mpl_cfg["write_nexus_out"])
    nexus_out_name = str(mpl_cfg["nexus_out_name"])
    trailing_name = str(mpl_cfg["trailing_name"])
    seed_placeholder = str(mpl_cfg["seed_placeholder"])

    bootstrap_threshold = mpl_cfg.get("bootstrap_threshold", None)
    runs_per_task = int(mpl_cfg["runs_per_task"])
    networks_to_keep = int(mpl_cfg["networks_to_keep"])
    threads = int(mpl_cfg["threads"])
    weights = mpl_cfg["operation_weights"]
    dendro = bool(mpl_cfg["dendroscope_format"])

    lines: List[str] = []
    lines.append("#NEXUS\n")
    lines.append("BEGIN TREES;")
    for tid in tree_ids:
        newick = tree_dict[tid].rstrip(";")
        lines.append(f"  TREE {tid} = [&R] {newick};")
    lines.append("END;\n")

    lines.append("BEGIN PHYLONET;")
    if write_nexus_out:
        lines.append(f'  Nexus_Out "{nexus_out_name}";')

    cmd = [
        "  InferNetwork_MPL",
        f"({','.join(tree_ids)})",
        str(max_retic),
    ]
    if bootstrap_threshold is not None:
        cmd.append(f"-b {bootstrap_threshold}")

    cmd += [
        f"-x {runs_per_task}",
        f"-w ({','.join(map(str, weights))})",
        f"-n {networks_to_keep}",
        f"-pl {threads}",
        f"-a {mapping_inline}",
        f"-rs {seed_placeholder}",
    ]
    if dendro:
        cmd.append("-di")
    if trailing_name:
        cmd.append(f'"{trailing_name}"')

    lines.append(" ".join(cmd) + ";")
    lines.append("END;\n")

    out_path.write_text("\n".join(lines))

# ----------------------------
# Local execution engine
# ----------------------------

def run_local_task(args_tuple: Tuple[Path, Path, Path, int, str]) -> None:
    run_dir, phylonet_jar, template_nex, task_id, mem_cfg = args_tuple
    
    run_dir.mkdir(parents=True, exist_ok=True)
    if (run_dir / "SUCCESS").exists():
        print(f"[INFO] Already complete: {run_dir}")
        return

    input_nex = run_dir / "input.nex"
    input_nex.write_text(template_nex.read_text())

    fixed_seed = os.environ.get("FIXED_SEED")
    if fixed_seed:
        task_seed = int(fixed_seed)
    else:
        job_mod = int(time.time()) % 100000
        seed_bias = int(os.environ.get("SEED_BIAS", "0"))
        task_seed = job_mod * 1000 + task_id + seed_bias

    (run_dir / "SEED.txt").write_text(f"{task_seed}\n")

    nex_content = input_nex.read_text()
    if "__SEED__" in nex_content:
        nex_content = nex_content.replace("__SEED__", str(task_seed))
        input_nex.write_text(nex_content)

    xmx_gb = 20
    digits = re.findall(r'\d+', mem_cfg)
    if digits:
        val = int(digits[0])
        if "g" in mem_cfg.lower():
            xmx_gb = val
        elif "m" in mem_cfg.lower():
            xmx_gb = max(8, int(val * 9 / 10 / 1024))
            
    tmp_dir = run_dir / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    out_log = run_dir / "output.txt"
    err_log = run_dir / "phylonet.log"

    java_cmd = [
        "java",
        f"-Xmx{xmx_gb}g",
        f"-Djava.io.tmpdir={tmp_dir}",
        "-jar",
        str(phylonet_jar),
        "input.nex"
    ]

    try:
        with open(out_log, "w") as fout, open(err_log, "w") as ferr:
            subprocess.run(java_cmd, cwd=run_dir, stdout=fout, stderr=ferr, check=True)
        
        success_lines = [
            "Run completed successfully",
            f"Seed: {task_seed}",
            f"Finished: {time.strftime('%a %b %d %H:%M:%S %Z %Y')}"
        ]
        (run_dir / "SUCCESS").write_text("\n".join(success_lines) + "\n")
        print(f"[OK] SUCCESS: {run_dir}")
        
    except subprocess.CalledProcessError as e:
        print(f"[ERROR] PhyloNet exit code: {e.returncode} in {run_dir}", file=sys.stderr)


def local_submit(cfg: dict, paths: RunPaths, k: int) -> None:
    jar = Path(cfg["phylonet_jar"]).resolve()
    ensure_exists(jar, "PhyloNet jar")

    out_base = paths.out_base
    kdir = out_base / f"maxretic_{k}"
    template = kdir / "input_template.nex"
    ensure_exists(template, "Template NEXUS")

    runs_dir = kdir / "runs"
    runs_dir.mkdir(parents=True, exist_ok=True)

    # Use run_count if specified, or check for array string fallback safely
    run_count = 20
    if "run_count" in cfg:
        run_count = int(cfg["run_count"])
    elif "slurm" in cfg and "array" in cfg["slurm"]:
        array_str = cfg["slurm"]["array"]
        if "-" in array_str:
            run_count = int(array_str.split("-")[1])
        else:
            run_count = int(array_str)

    mem_cfg = "20G"
    if "mem" in cfg:
        mem_cfg = cfg["mem"]
    elif "slurm" in cfg and "mem" in cfg["slurm"]:
        mem_cfg = cfg["slurm"]["mem"]

    tasks = []
    for idx in range(1, run_count + 1):
        run_dir = runs_dir / f"run_{idx:03d}"
        tasks.append((run_dir, jar, template, idx, mem_cfg))

    max_workers = int(cfg.get("local_parallel_tasks", 1))
    print(f"[INFO] Launching execution pool for k={k} ({len(tasks)} runs) using {max_workers} worker(s)...")
    
    with Pool(processes=max_workers) as pool:
        pool.map(run_local_task, tasks)

# ----------------------------
# Status + summarize
# ----------------------------

RE_INF_HEADER   = re.compile(r"^\s*Inferred\s+Network\s+#1\s*:\s*$", re.IGNORECASE)
RE_NEXT_INF     = re.compile(r"^\s*Inferred\s+Network\s+#\d+\s*:\s*$", re.IGNORECASE)
RE_TOTAL_LOGP   = re.compile(r"^\s*Total\s+log\s+probability\s*:\s*([-+0-9.eE]+)\s*$")
RE_DENDRO       = re.compile(r"^\s*Visualize\s+in\s+Dendroscope\s*:\s*(.+)\s*$")

def parse_run_output(output_file: Path) -> Tuple[Optional[float], Optional[str]]:
    try:
        lines = output_file.read_text(errors="ignore").splitlines()
    except Exception:
        return (None, None)

    start_idx = None
    for i, line in enumerate(lines):
        if RE_INF_HEADER.match(line):
            start_idx = i
            break
    if start_idx is None:
        return (None, None)

    end_idx = len(lines)
    for j in range(start_idx + 1, len(lines)):
        if RE_NEXT_INF.match(lines[j]):
            end_idx = j
            break

    score: Optional[float] = None
    dendro: Optional[str] = None
    for line in lines[start_idx:end_idx]:
        m = RE_TOTAL_LOGP.match(line)
        if m:
            try:
                score = float(m.group(1))
            except ValueError:
                score = None
        m2 = RE_DENDRO.match(line)
        if m2:
            dendro = m2.group(1).strip()

    return (score, dendro)

def cmd_plan(cfg: dict, paths: RunPaths) -> None:
    mpl = cfg["mpl"]
    print("=== PLAN ===")
    print("Input NWK:     ", paths.nwk_path)
    print("Run ID:        ", paths.run_id)
    print("Output base:   ", paths.out_base)
    print("k values:      ", cfg["max_reticulations"])
    print("MPL -b:        ", mpl.get("bootstrap_threshold", None))
    print("MPL threads:   ", mpl["threads"])
    print()
    print("Next suggested commands:")
    print(f"  build:     python3 {Path(__file__).name} --config <cfg> build")
    print(f"  submit:    python3 {Path(__file__).name} --config <cfg> submit --k all")
    print(f"  status:    python3 {Path(__file__).name} --config <cfg> status")
    print(f"  summarize:  python3 {Path(__file__).name} --config <cfg> summarize")
    print(f"  plot:      python3 {Path(__file__).name} --config <cfg> plot --k all --top-per-k 5")


def cmd_build(cfg: dict, paths: RunPaths) -> None:
    ensure_exists(paths.nwk_path, "Multi-tree NWK")

    out_base = paths.out_base
    out_base.mkdir(parents=True, exist_ok=True)

    (out_base / "RUN_CONFIG.used.json").write_text(json.dumps(cfg, indent=2) + "\n")
    (out_base / "RUN_CONFIG.path.txt").write_text(str(Path(args.config).resolve()) + "\n")

    print("[INFO] Parsing gene trees:", paths.nwk_path)
    id2nw, all_labels, tids = parse_multitree_file(paths.nwk_path)
    print(f"[INFO] Trees: {len(tids)}  Unique taxa: {len(all_labels)}")

    spmap = build_species_to_alleles_map(all_labels)
    mapping_inline = format_species_mapping(spmap)
    write_metadata(out_base, spmap, mapping_inline)

    for k in cfg["max_reticulations"]:
        k = int(k)
        tmpl = out_base / f"maxretic_{k}" / "input_template.nex"
        write_nexus_template(tmpl, tids, id2nw, mapping_inline, k, cfg["mpl"])
        print("[OK] Wrote template:", tmpl)

    write_next_steps(out_base, [
        "Templates built.",
        "Next:",
        f"  Submit all k: python3 scripts/PhyloNet/phylonet_mpl_orchestrator.py --config {Path(args.config).resolve()} submit --k all",
        "  Or submit one k: ... submit --k 2",
    ])
    print("[DONE] Build complete.")
    print("[NEXT] Submit jobs with: submit --k all")

def cmd_submit(cfg: dict, paths: RunPaths, k_arg: str) -> None:
    out_base = paths.out_base
    ensure_exists(out_base, "Run output base (did build run?)")

    ks = cfg["max_reticulations"]
    if k_arg.lower() == "all":
        submit_ks = [int(x) for x in ks]
    else:
        submit_ks = [int(k_arg)]
        if submit_ks[0] not in [int(x) for x in ks]:
            die(f"k={submit_ks[0]} not present in config max_reticulations={ks}")

    for k in submit_ks:
        local_submit(cfg, paths, k)

    write_next_steps(out_base, [
        "Jobs submitted.",
        "Next:",
        f"  Check status: python3 scripts/PhyloNet/phylonet_mpl_orchestrator.py --config {Path(args.config).resolve()} status",
        f"  Summarize:    python3 scripts/PhyloNet/phylonet_mpl_orchestrator.py --config {Path(args.config).resolve()} summarize",
        f"  Plot (after successes): python3 scripts/PhyloNet/phylonet_mpl_orchestrator.py --config {Path(args.config).resolve()} plot --k all --top-per-k 5",
    ])
    print("[DONE] Submit complete.")
    print("[NEXT] Check status with: status")


def cmd_status(cfg: dict, paths: RunPaths) -> None:
    out_base = paths.out_base
    ensure_exists(out_base, "Run output base")

    ks = [int(x) for x in cfg["max_reticulations"]]
    print("=== STATUS ===")
    print("Run:", paths.run_id)
    for k in ks:
        runs_dir = out_base / f"maxretic_{k}" / "runs"
        if not runs_dir.exists():
            print(f"k={k}: runs_dir missing")
            continue
        run_dirs = sorted([p for p in runs_dir.glob("run_*") if p.is_dir()])
        success = sum((p / "SUCCESS").exists() for p in run_dirs)
        total = len(run_dirs)
        print(f"k={k}: SUCCESS {success}/{total}  ({runs_dir})")

    print()
    print("Next suggested commands:")
    print(f"  summarize: python3 {Path(__file__).name} --config <cfg> summarize")

def cmd_summarize(cfg: dict, paths: RunPaths, k_arg: str, top_n: int, top_dendro: int) -> None:
    out_base = paths.out_base
    ensure_exists(out_base, "Run output base")

    ks_all = [int(x) for x in cfg["max_reticulations"]]
    ks = ks_all if k_arg.lower() == "all" else [int(k_arg)]

    rows: List[Tuple[int, str, float, str]] = []
    for k in ks:
        runs_dir = out_base / f"maxretic_{k}" / "runs"
        if not runs_dir.exists():
            continue
        for run_dir in sorted(runs_dir.glob("run_*")):
            if not (run_dir / "SUCCESS").exists():
                continue
            out = run_dir / "output.txt"
            if not out.exists():
                continue
            score, dendro = parse_run_output(out)
            if score is None:
                continue
            rows.append((k, run_dir.name, score, dendro or ""))

    if not rows:
        print("[INFO] No parsable successful runs found yet.")
        return

    rows.sort(key=lambda x: x[2], reverse=True)

    summary_dir = out_base / "summary"
    summary_dir.mkdir(parents=True, exist_ok=True)

    tsv = summary_dir / f"ranked_{'all' if k_arg.lower()=='all' else 'k'+str(int(k_arg))}.tsv"
    with open(tsv, "w") as f:
        f.write("k\trun\ttotal_log_prob\tdendroscope\n")
        for k, run, score, dendro in rows:
            f.write(f"{k}\t{run}\t{score}\t{dendro}\n")

    print("=== SUMMARY ===")
    print("Run:", paths.run_id)
    print(f"Written: {tsv}")
    print()
    print(f"Top {min(top_n, len(rows))} by score:")
    for i, (k, run, score, _) in enumerate(rows[:top_n], start=1):
        print(f"{i:3d}  k={k}  {run}  score={score:.9f}")

    print()
    print(f"Top {min(top_dendro, len(rows))} Dendroscope strings:")
    for i, (k, run, score, dendro) in enumerate(rows[:top_dendro], start=1):
        print(f"\n[{i}] k={k}  {run}  score={score:.9f}")
        print(dendro if dendro else "(none found)")

    print()
    print("Next suggested action:")
    print(f"  Plot: python3 {Path(__file__).name} --config {Path(args.config).resolve()} plot --k {k_arg} --top-per-k 5")
    print("  Inspect the best run directory and copy out best network / dendroscope string as needed.")


def cmd_plot(
    cfg: dict,
    paths: RunPaths,
    k_arg: str,
    top_per_k: int,
    rows_per_page: int,
    canon_method: str,
    julia_exe: Optional[str],
    julia_project: Optional[str],
) -> None:
    out_base = paths.out_base
    ensure_exists(out_base, "Run output base (did build run?)")

    plot_script = Path(__file__).with_name("phylonet_mpl_plot_networks.py")
    ensure_exists(plot_script, "Plotting script")

    cmd = [
        "python3",
        str(plot_script),
        "--config",
        str(Path(args.config).resolve()),
        "--k",
        str(k_arg),
        "--top-per-k",
        str(int(top_per_k)),
        "--rows-per-page",
        str(int(rows_per_page)),
        "--canon-method",
        str(canon_method),
        "--log-level",
        "INFO",
    ]
    if julia_exe:
        cmd += ["--julia-exe", str(julia_exe)]
    if julia_project:
        cmd += ["--julia-project", str(julia_project)]

    print("[INFO] Plot command:", " ".join(cmd))
    subprocess.run(cmd, check=True)

    write_next_steps(out_base, [
        "Plots generated.",
        "Next:",
        f"  Open plots in: {out_base}/plots/",
        f"  Or re-run with different options: python3 {Path(__file__).name} --config {Path(args.config).resolve()} plot --k all --top-per-k 5",
    ])
    print("[DONE] Plot complete.")
    print(f"[NEXT] See: {out_base}/plots/")


# ----------------------------
# CLI
# ----------------------------

parser = argparse.ArgumentParser(description="Single orchestrator for PhyloNet MPL (build, submit, status, summarize).")
parser.add_argument("--config", required=True, help="Path to JSON config.")
sub = parser.add_subparsers(dest="cmd", required=True)

sub.add_parser("plan", help="Show derived run_id and paths; suggest next steps.")
sub.add_parser("build", help="Build templates and metadata under the derived run directory.")

p_submit = sub.add_parser("submit", help="Submit arrays local process pool for one k or all.")
p_submit.add_argument("--k", default="all", help="k value (e.g. 2) or 'all'.")

sub.add_parser("status", help="Count SUCCESS per k.")

p_sum = sub.add_parser("summarize", help="Rank successful runs by 'Inferred Network #1' score.")
p_sum.add_argument("--k", default="all", help="k value (e.g. 2) or 'all'.")
p_sum.add_argument("--top-n", type=int, default=20)
p_sum.add_argument("--top-dendro", type=int, default=5)

p_plot = sub.add_parser("plot", help="Render top networks per k into a PDF (calls phylonet_mpl_plot_networks.py).")
p_plot.add_argument("--k", default="all", help="k value (e.g. 2) or 'all'.")
p_plot.add_argument("--top-per-k", type=int, default=5, help="How many top networks per k to plot.")
p_plot.add_argument("--rows-per-page", type=int, default=3, help="How many k rows per page in the PDF grid.")
p_plot.add_argument("--canon-method", default="julia_subprocess", choices=["none", "julia_subprocess"])
p_plot.add_argument("--julia-exe", default="/burg-archive/dsi/users/dt2733/miniconda3/envs/phylo/bin/julia", help="Julia executable path (optional).")
p_plot.add_argument("--julia-project", default=None, help="JULIA_PROJECT path (optional).")


args = parser.parse_args()

cfg_path = Path(args.config).resolve()
cfg = read_json(cfg_path)
paths = resolve_paths(cfg)

ensure_exists(paths.project_root, "Project root")
ensure_exists(Path(cfg["phylonet_jar"]).resolve(), "PhyloNet jar")
ensure_exists(paths.nwk_path, "Input multi-tree NWK")

if args.cmd == "plan":
    cmd_plan(cfg, paths)
elif args.cmd == "build":
    cmd_build(cfg, paths)
elif args.cmd == "submit":
    cmd_submit(cfg, paths, args.k)
elif args.cmd == "status":
    cmd_status(cfg, paths)
elif args.cmd == "summarize":
    cmd_summarize(cfg, paths, args.k, args.top_n, args.top_dendro)
elif args.cmd == "plot":
    cmd_plot(cfg, paths, args.k, args.top_per_k, args.rows_per_page, args.canon_method, args.julia_exe, args.julia_project)

else:
    die("Unknown command")