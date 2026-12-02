#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
phylonet_mpl_plot_networks.py

Plot top PhyloNet MPL networks (per k) into a combined PDF, using ToyTree/ToyPlot.

Design goals
- Fully compatible with phylonet_mpl_orchestrator.py:
  - Reads the SAME JSON config file
  - Derives the SAME run_id and out_base directory (must match orchestrator resolve_paths())
  - Scans out_base/maxretic_{k}/runs/run_*/output.txt (only those with SUCCESS)
  - Extracts the "Inferred Network #1" network string and score (supports k=0 and k>0)
  - Preserves the legacy "eNewick -> ToyTree admixture edges" parsing behavior

Outputs
- out_base/plots/<config-stem>-REPORT.pdf
  (elbow plot page first, then network grid pages, then summary pages with strings)

Dependencies
- toyplot, toytree, PyPDF2
Optional
- Julia + PhyloNetworks for canonicalizing "major (higher-γ) parent inline/backbone"

New in this version
1) Parallel Julia canonicalization (optional):
   - --julia-workers N (default 1)
   - Canonicalization happens as a pre-pass *before* any plotting, so ToyPlot/ToyTree
     rendering remains single-threaded and deterministic.
2) Pagination for large --top-per-k:
   - The grid is hard-limited to MAX_COLS_PER_ROW=5 columns.
   - Each PDF page shows up to MAX_ROWS_PER_PAGE=3 rows.
   - If a single k has >5 networks, it is automatically split into multiple rows,
     spread over multiple pages as needed (e.g., top 200 -> 40 rows -> 14 pages).

Notes on safety / conflicts
- Parallelization is restricted to Julia subprocess calls and uses a thread pool.
- The Julia script is written once (atomically) before workers start.
- Results are collected in the main thread and applied immutably to plotting inputs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import re
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

from concurrent.futures import ThreadPoolExecutor, as_completed

import toyplot
from toyplot import pdf as toyplot_pdf
import toytree
from PyPDF2 import PdfMerger

LOG = logging.getLogger("phylonet_mpl_plot")

# Hard design limits (per request)
MAX_COLS_PER_ROW = 3
MAX_ROWS_PER_PAGE = 3


# ============================================================================
# Config + run-id derivation (MUST match orchestrator resolve_paths())
# ============================================================================

def _die(msg: str, code: int = 2) -> None:
    raise SystemExit(f"[ERROR] {msg}")


def _read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except Exception as e:
        _die(f"Failed reading JSON config {path}: {e}")


def _canonical_json_bytes(obj: dict) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")


def _short_hash(obj: dict, n: int = 8) -> str:
    h = hashlib.sha256(_canonical_json_bytes(obj)).hexdigest()
    return h[:n]


@dataclass(frozen=True)
class RunPaths:
    project_root: Path
    nwk_path: Path
    out_base: Path
    run_id: str


def resolve_paths_from_cfg(cfg: dict) -> RunPaths:
    """
    Must match phylonet_mpl_orchestrator.py resolve_paths().

    run_id = f"{dataset_id}__mpl__k{kmin}-{kmax}__{btag}__pl{pl}__x{x}__n{n}__h{h}"
    out_base = results_root / run_id
    """
    project_root = Path(cfg["project_root"]).resolve()

    nwk = Path(cfg["multitree_file"])
    if not nwk.is_absolute():
        nwk = (project_root / nwk).resolve()

    results_root = (project_root / cfg["results_root"]).resolve()

    mpl = cfg["mpl"]
    ks = cfg["max_reticulations"]
    kmin, kmax = min(ks), max(ks)

    dataset_id = nwk.stem
    b = mpl.get("bootstrap_threshold", None)
    btag = f"b{b}" if b is not None else "bNone"
    pl = mpl["threads"]
    x = mpl["runs_per_task"]
    n = mpl["networks_to_keep"]

    h = _short_hash(cfg, n=8)

    run_id = f"{dataset_id}__mpl__k{kmin}-{kmax}__{btag}__pl{pl}__x{x}__n{n}__h{h}"
    out_base = (results_root / run_id).resolve()

    return RunPaths(project_root=project_root, nwk_path=nwk, out_base=out_base, run_id=run_id)


# ============================================================================
# Detect successful runs + parse best network strings
# ============================================================================

RE_INF_HEADER = re.compile(r"^\s*Inferred\s+Network\s+#1\s*:\s*$", re.IGNORECASE)
RE_NEXT_INF = re.compile(r"^\s*Inferred\s+Network\s+#\d+\s*:\s*$", re.IGNORECASE)
RE_TOTAL_LOGP = re.compile(r"^\s*Total\s+log\s+probability\s*:\s*([-+0-9.eE]+)\s*$")
RE_MAXRETIC_DIR = re.compile(r"^maxretic_(\d+)$")


def list_available_k(out_base: Path) -> List[int]:
    ks: List[int] = []
    if not out_base.is_dir():
        return ks
    for p in out_base.iterdir():
        if not p.is_dir():
            continue
        m = RE_MAXRETIC_DIR.match(p.name)
        if not m:
            continue
        try:
            ks.append(int(m.group(1)))
        except ValueError:
            pass
    return sorted(set(ks))


def parse_inferred_net1_block(output_file: Path) -> Tuple[Optional[float], Optional[str]]:
    """
    Return (score, newick_string) for Inferred Network #1.

    IMPORTANT: Uses the raw eNewick line immediately above "Total log probability:",
    NOT the "Visualize in Dendroscope:" line. The Dendroscope format does not include
    gamma values in the standard ::gamma notation.

    Works for k=0 (no ::gamma anywhere) because no '::' requirement exists.
    """
    try:
        lines = output_file.read_text(errors="ignore").splitlines()
    except Exception as e:
        LOG.warning("Failed to read output file %s: %s", output_file, e)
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
    nwk: Optional[str] = None

    for i in range(start_idx, end_idx):
        m = RE_TOTAL_LOGP.match(lines[i])
        if not m:
            continue
        try:
            score = float(m.group(1))
        except ValueError:
            score = None
        if i > start_idx:
            cand = lines[i - 1].strip()
            if cand.startswith("(") and cand.endswith(";"):
                nwk = cand
            else:
                LOG.warning("Line above score is not valid newick in %s: %s", output_file, cand[:100])
        break

    return (score, nwk)


Entry = Tuple[int, str, float, str]  # (k, run_name, score, newick)


def collect_top_networks_for_k(out_base: Path, k: int, top_per_k: int) -> Tuple[List[Entry], int]:
    """
    Returns (sorted list of (k, run_name, score, newick), total_count).
    Only includes runs with SUCCESS.
    total_count is the number of successful runs before filtering to top_per_k.
    """
    rows: List[Entry] = []
    runs_dir = out_base / f"maxretic_{k}" / "runs"
    if not runs_dir.is_dir():
        LOG.warning("Runs directory does not exist: %s", runs_dir)
        return (rows, 0)

    for run_dir in sorted(runs_dir.glob("run_*")):
        if not run_dir.is_dir():
            continue
        if not (run_dir / "SUCCESS").exists():
            continue
        out = run_dir / "output.txt"
        if not out.exists():
            continue
        score, nwk = parse_inferred_net1_block(out)
        if score is None or not nwk:
            continue
        rows.append((k, run_dir.name, score, nwk))

    total_count = len(rows)
    rows.sort(key=lambda x: x[2], reverse=True)
    LOG.info("k=%d: found %d successful runs, returning top %d", k, total_count, min(total_count, top_per_k))
    return (rows[:max(1, int(top_per_k))], total_count)


# ============================================================================
# Canonicalization (optional): make major-γ parent inline/backbone
# ============================================================================

_JULIA_SCRIPT_PATH: Optional[Path] = None

_JULIA_SCRIPT_SOURCE = r"""#= rewrite_major_backbone.jl =#
import Pkg
try
    using PhyloNetworks
catch
    @error "PhyloNetworks not available (install in JULIA_PROJECT)."
    exit(20)
end
const PN = PhyloNetworks

edge_length(e) = PN.getlengths([e])[1]
edge_gamma(e)  = getfield(e, :gamma)

function is_hybrid(n)
    try
        return length(PN.getparents(n)) > 1
    catch
        return false
    end
end

function parent_edges_with_gamma(h)
    pars = PN.getparents(h)
    @assert length(pars) == 2 "Hybrid node must have exactly 2 parents."
    e1 = PN.getconnectingedge(pars[1], h)
    e2 = PN.getconnectingedge(pars[2], h)
    return (e1, edge_gamma(e1)), (e2, edge_gamma(e2))
end

function major_parent_edge(h)
    (e1, g1), (e2, g2) = parent_edges_with_gamma(h)
    return (g1 >= g2) ? e1 : e2
end

mutable struct HybIndex
    map::Dict{Any,Int}
    done::Set{Any}
    next::Int
end
HybIndex() = HybIndex(Dict{Any,Int}(), Set{Any}(), 1)
function hindex!(hx::HybIndex, hnode)
    if !haskey(hx.map, hnode)
        hx.map[hnode] = hx.next
        hx.next += 1
    end
    return hx.map[hnode]
end

function serialize_from(node, parent, hx::HybIndex)
    children = PN.getchildren(node)
    if isempty(children)
        return String(node.name)
    end
    parts = String[]
    for ch in children
        e = PN.getconnectingedge(node, ch)
        len = edge_length(e)
        if is_hybrid(ch)
            e_major = major_parent_edge(ch)
            hk = hindex!(hx, ch)
            if e === e_major
                if !(ch in hx.done)
                    subtree = serialize_from(ch, node, hx)
                    push!(hx.done, ch)
                    g = edge_gamma(e)
                    push!(parts, "($(subtree))#H$(hk):$(len)::$(g)")
                else
                    g = edge_gamma(e)
                    push!(parts, "#H$(hk):$(len)::$(g)")
                end
            else
                g = edge_gamma(e)
                push!(parts, "#H$(hk):$(len)::$(g)")
            end
        else
            subtree = serialize_from(ch, node, hx)
            push!(parts, "$(subtree):$(len)")
        end
    end
    return "(" * join(parts, ",") * ")"
end

function read_network_from_string(nw::AbstractString)
    tmp = tempname() * ".newick"
    open(tmp, "w") do io
        write(io, nw)
    end
    return PN.readTopology(tmp)
end

function serialize_major_backbone(net::PN.HybridNetwork)
    PN.checkroot!(net)
    root = PN.getroot(net)
    hx = HybIndex()
    return serialize_from(root, nothing, hx) * ";"
end

nw = read(stdin, String)
net = read_network_from_string(nw)
print(serialize_major_backbone(net))
"""


def _ensure_julia_script() -> Path:
    """
    Write the Julia helper script to a stable temp location once.
    Called before running Julia workers to avoid races.
    """
    global _JULIA_SCRIPT_PATH
    if _JULIA_SCRIPT_PATH and _JULIA_SCRIPT_PATH.exists():
        return _JULIA_SCRIPT_PATH

    tmp_dir = Path(tempfile.gettempdir()) / "phylonet_tools"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    path = tmp_dir / "rewrite_major_backbone.jl"

    # Atomic-ish write: write to temp, then rename.
    if not path.exists() or path.read_text(encoding="utf-8", errors="ignore") != _JULIA_SCRIPT_SOURCE:
        tmp_path = path.with_suffix(".jl.tmp")
        tmp_path.write_text(_JULIA_SCRIPT_SOURCE, encoding="utf-8")
        tmp_path.replace(path)

    _JULIA_SCRIPT_PATH = path
    LOG.debug("Julia script ready at: %s", path)
    return path


def julia_subprocess_rewrite_once(
    nwk: str,
    *,
    julia_exe: str,
    julia_project: Optional[str],
    timeout_s: int = 120,
    script_path: Optional[Path] = None,
) -> str:
    """
    Rewrite network so that the inline/backbone occurrence of each hybrid (#Hk)
    is the major (higher-γ) parent.

    Returns original string on failure.

    This function is intentionally *stateless* (no global cache), so it can be
    safely called from multiple threads.
    """
    if "#H" not in nwk:
        return nwk

    script = script_path if script_path else _ensure_julia_script()

    env = os.environ.copy()
    if julia_project:
        env["JULIA_PROJECT"] = julia_project

    cmd = [julia_exe, "--startup-file=no", "--color=no", "-q", str(script)]

    try:
        proc = subprocess.run(
            cmd,
            input=nwk.encode("utf-8"),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            env=env,
            check=False,
            timeout=timeout_s,
        )

        if proc.returncode == 0 and proc.stdout:
            out = proc.stdout.decode("utf-8", "ignore").strip()
            if out.startswith("(") and out.endswith(";"):
                return out

        # Failure path: log a bit, return original.
        stderr_text = proc.stderr.decode("utf-8", "ignore").strip()
        if proc.returncode == 20:
            LOG.error("Julia: PhyloNetworks not available in the Julia environment (return code 20).")
        if stderr_text:
            LOG.debug("Julia stderr (first 500 chars): %s", stderr_text[:500])
        return nwk

    except subprocess.TimeoutExpired:
        LOG.warning("Julia rewrite timed out after %d seconds", timeout_s)
        return nwk
    except FileNotFoundError:
        LOG.error("Julia executable not found: %s", julia_exe)
        return nwk
    except Exception as e:
        LOG.warning("Julia rewrite exception (%s: %s); using original string.", type(e).__name__, e)
        return nwk


def canonicalize_entries_in_parallel(
    entries_by_k: Dict[int, List[Entry]],
    *,
    canon_method: str,
    julia_exe: str,
    julia_project: Optional[str],
    julia_workers: int,
    julia_timeout_s: int,
) -> Dict[int, List[Entry]]:
    """
    Returns a new entries_by_k dict where newick strings are replaced by their
    canonicalized versions (when enabled).

    Parallelization is isolated to the Julia subprocess calls.
    """
    if canon_method != "julia_subprocess":
        return entries_by_k
    if julia_workers < 1:
        julia_workers = 1

    script_path = _ensure_julia_script()

    # Unique strings only (canonicalization can be expensive).
    unique_nwks: List[str] = []
    seen: set[str] = set()
    for _, entries in entries_by_k.items():
        for (_, _, _, nwk) in entries:
            if "#H" not in nwk:
                continue
            if nwk in seen:
                continue
            seen.add(nwk)
            unique_nwks.append(nwk)

    if not unique_nwks:
        LOG.info("Canonicalization: no hybrid networks found; skipping Julia.")
        return entries_by_k

    LOG.info(
        "Canonicalization (Julia): %d unique hybrid networks; workers=%d; timeout=%ds",
        len(unique_nwks), julia_workers, julia_timeout_s
    )

    mapping: Dict[str, str] = {}

    if julia_workers == 1:
        for i, nwk in enumerate(unique_nwks, start=1):
            out = julia_subprocess_rewrite_once(
                nwk, julia_exe=julia_exe, julia_project=julia_project,
                timeout_s=julia_timeout_s, script_path=script_path
            )
            mapping[nwk] = out
            if i % 25 == 0 or i == len(unique_nwks):
                LOG.info("Canonicalization progress: %d/%d", i, len(unique_nwks))
    else:
        # Thread pool: each task is "spawn Julia, wait, parse stdout". No shared state.
        with ThreadPoolExecutor(max_workers=julia_workers) as ex:
            fut_to_nwk = {
                ex.submit(
                    julia_subprocess_rewrite_once,
                    nwk,
                    julia_exe=julia_exe,
                    julia_project=julia_project,
                    timeout_s=julia_timeout_s,
                    script_path=script_path,
                ): nwk
                for nwk in unique_nwks
            }
            done = 0
            for fut in as_completed(fut_to_nwk):
                nwk = fut_to_nwk[fut]
                try:
                    mapping[nwk] = fut.result()
                except Exception as e:
                    LOG.warning("Canonicalization task failed (%s); using original string.", e)
                    mapping[nwk] = nwk
                done += 1
                if done % 25 == 0 or done == len(unique_nwks):
                    LOG.info("Canonicalization progress: %d/%d", done, len(unique_nwks))

    # Apply mapping to entries (immutable rewrite)
    out_by_k: Dict[int, List[Entry]] = {}
    changed = 0
    for k, entries in entries_by_k.items():
        new_entries: List[Entry] = []
        for (kk, run, score, nwk) in entries:
            nwk2 = mapping.get(nwk, nwk)
            if nwk2 != nwk:
                changed += 1
            new_entries.append((kk, run, score, nwk2))
        out_by_k[k] = new_entries

    LOG.info("Canonicalization complete: %d/%d entries changed (post-dedup).", changed, sum(len(v) for v in entries_by_k.values()))
    return out_by_k


# ============================================================================
# eNewick -> ToyTree admixture edges (LOCAL PARSER - ALWAYS USED)
# ============================================================================

ParseFn = Callable[[str | Path], Tuple["toytree.ToyTree", list]]  # return (tt, admixture_edges)


def _local_parse_network_to_tree_and_admix(net: str | Path):
    """
    Local network parser for converting eNewick to ToyTree + admixture edges.

    It works by transforming PhyloNet eNewick hybrid annotations into a ToyTree-parsable
    Newick string by moving gamma into the hybrid node label, then reconstructing
    admixture edges by pairing the two occurrences of each #Hk.

    Transformations:
      #Hk:::<gamma>          -> #Hk-gamma-<gamma>
      #Hk:<len>::<gamma>     -> #Hk-gamma-<gamma>:<len>

    Then:
      - Build ToyTree
      - For each hybrid base (#Hk), find one leaf occurrence (source) and one internal
        occurrence (destination), extract gamma, delete the hybrid nodes, and record an
        admixture edge connecting donor-descendants to recipient-descendants.
    """
    # ---------- read string ----------
    if ";" not in str(net):
        netp = Path(net)
        with open(netp, "rt", encoding="utf-8") as fh:
            s = fh.readline().split(";")[0] + ";"
    else:
        s = str(net).split(";")[0] + ";"

    # ---------- normalize ----------
    s = re.sub(r"\s+", "", s)

    # Number pattern: decimals + scientific notation
    NUM = r"[-+]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?"

    # #H1:::0.7 -> #H1-gamma-0.7
    s = re.sub(rf"(#\w+):::({NUM})", r"\1-gamma-\2", s)

    # #H1:1e-06::0.7 -> #H1-gamma-0.7:1e-06
    s = re.sub(rf"(#\w+):({NUM})::({NUM})", r"\1-gamma-\3:\2", s)

    # Safety net for odd formatting
    if "::" in s:
        s = re.sub(r"(#\w+):([^:(),;]+)::([^:(),;]+)", r"\1-gamma-\3:\2", s)

    # Last resort: strip remaining :: to avoid ToyTree crash (gamma may be lost)
    if "::" in s:
        LOG.warning("Residual '::' after transformation; stripping (gamma may be lost).")
        s = re.sub(r"(#\w+):([^:(),;]+)::([^:(),;]+)", r"\1:\2", s)

    # ---------- parse tree ----------
    tt = toytree.tree(s)
    try:
        tt = tt.mod.ladderize(direction=True)
    except Exception:
        pass

    admixture_edges: List[Tuple[List[str], List[str], float, dict, str]] = []

    def _collect_hnodes_grouped_by_base(_tt) -> Dict[str, Dict[str, list]]:
        grouped: Dict[str, Dict[str, list]] = {}
        for n in _tt.get_nodes():
            nm = str(getattr(n, "name", ""))
            if not nm.startswith("#H"):
                continue
            base = nm.split("-gamma-", 1)[0]  # e.g. "#H1"
            rec = grouped.setdefault(base, {"src": [], "dest": []})
            if n.is_leaf():
                rec["src"].append(n)
            else:
                rec["dest"].append(n)
        return grouped

    while True:
        groups = _collect_hnodes_grouped_by_base(tt)

        if not groups:
            try:
                tt.mod.remove_unary_nodes(inplace=True)
            except Exception:
                pass
            try:
                tt = tt.mod.ladderize(direction=True)
            except Exception:
                pass
            break

        base = sorted(groups.keys())[0]
        srcs = groups[base]["src"]
        dests = groups[base]["dest"]

        # Malformed hybrid group: delete anything found and continue
        if not srcs or not dests:
            LOG.warning("Malformed hybrid group %s: missing src or dest, skipping", base)
            for n in srcs + dests:
                try:
                    n._delete()
                except Exception:
                    pass
            tt._update()
            continue

        src = srcs[0]
        dest = dests[0]

        # Extract gamma from src name, if present
        name_src = str(getattr(src, "name", ""))
        if "-gamma-" in name_src:
            prop = name_src.rsplit("-gamma-", 1)[1]
        else:
            prop = "0.5"
            LOG.warning("No gamma found for %s, defaulting to 0.5", base)

        # Donor clade = descendants of src parent (excluding any #H labels)
        up = getattr(src, "_up", None)
        desc1 = [x for x in (up.get_leaf_names() if up else []) if not str(x).startswith("#H")]
        src._delete()

        # Recipient clade = descendants of dest (excluding any #H labels)
        desc0 = [x for x in dest.get_leaf_names() if not str(x).startswith("#H")]
        dest._delete()

        tt._update()

        try:
            label = f"{float(prop):.3g}"
        except Exception:
            label = str(prop)

        admixture_edges.append((desc0, desc1, 0.5, {}, label))

    return tt, admixture_edges


def get_network_parser() -> ParseFn:
    # Always use the local parser to ensure gamma handling stays consistent.
    return _local_parse_network_to_tree_and_admix


PARSE_NETWORK_TO_TREE_AND_ADMIX: ParseFn = get_network_parser()


# ============================================================================
# Plot styling + drawing
# ============================================================================

@dataclass
class PlotStyle:
    # page/layout
    page_width_in: float = 11.0
    page_height_in: float = 8.5
    dpi: int = 100
    rows_per_page: int = MAX_ROWS_PER_PAGE
    cols_per_row: int = MAX_COLS_PER_ROW
    right_label_gutter_px: int = 120

    # tree drawing
    show_tip_labels: bool = True
    tip_font_size: int = 9
    edge_width: float = 1.6
    use_edge_lengths: bool = False
    title_font_size: int = 10

    # reticulation edges
    admix_colors: Tuple[str, ...] = ("#C2185B", "#7B1FA2", "#1976D2", "#00796B", "#F57C00", "#455A64")
    admix_stroke_width: float = 2.0
    admix_opacity: float = 0.9

    # admixture labels (manual)
    suppress_admix_labels: bool = True
    admix_label_font_size: int = 9
    admix_label_offset_y: int = 13

    # optional outgroup styling
    outgroup_prefix: str = "Alternanthera"
    outgroup_color: str = "#D62728"
    default_tip_color: str = "#444444"


def _tip_color(label: str, style: PlotStyle) -> str:
    return style.outgroup_color if label.startswith(style.outgroup_prefix) else style.default_tip_color


def sort_admixture_edges(
    admix: List[Tuple[List[str], List[str], float, dict, str]],
    method: str = "gamma",
) -> List[Tuple[List[str], List[str], float, dict, str]]:
    if not admix or method == "none":
        return admix

    def first_taxon(clade: List[str]) -> str:
        return min(clade) if clade else ""

    def gamma(edge: Tuple) -> float:
        try:
            return float(edge[4])
        except Exception:
            return 0.5

    if method == "gamma":
        return sorted(admix, key=gamma, reverse=True)
    if method == "recipient":
        return sorted(admix, key=lambda e: first_taxon(e[0]))
    if method == "donor":
        return sorted(admix, key=lambda e: first_taxon(e[1]))
    if method == "recipient_donor":
        return sorted(admix, key=lambda e: (first_taxon(e[0]), first_taxon(e[1])))

    LOG.warning("Unknown admixture sort method '%s', using 'gamma'.", method)
    return sorted(admix, key=gamma, reverse=True)


def style_admix_edges(admix, style: PlotStyle):
    """
    Style admixture edges with colors. Returns:
      - styled edges (with labels suppressed if configured)
      - label_info list (gamma label text, color) for manual annotation
    """
    styled = []
    label_info = []
    for i, (d0, d1, bend, style_dict, label) in enumerate(admix):
        col = style.admix_colors[i % len(style.admix_colors)]
        sty = dict(style_dict or {})
        sty.update({
            "stroke": col,
            "stroke-width": style.admix_stroke_width,
            "stroke-opacity": style.admix_opacity,
            "fill": "none",
        })
        lbl = "" if style.suppress_admix_labels else label
        styled.append((d0, d1, bend, sty, lbl))
        label_info.append((label, col))
    return styled, label_info


def draw_network_panel(
    canvas,
    x0: float,
    x1: float,
    y0: float,
    y1: float,
    *,
    title: str,
    nwk: str,
    style: PlotStyle,
    admix_sort: str = "gamma",
) -> None:
    """Draw a single network panel with tree and admixture edges."""
    axes = canvas.cartesian(bounds=(x0, x1, y0, y1), show=False, margin=10)

    # Convert network string into (tree, admixture_edges)
    tt, admix = PARSE_NETWORK_TO_TREE_AND_ADMIX(nwk)

    # Sort admixture edges for consistent coloring
    admix = sort_admixture_edges(admix, method=admix_sort)

    # Tip styling
    tips = tt.get_tip_labels()
    if style.show_tip_labels:
        tt.style.tip_labels = tips
        tt.style.tip_labels_colors = [_tip_color(t, style) for t in tips]
        try:
            tt.style.tip_labels_style["font-size"] = style.tip_font_size
        except Exception:
            pass
    else:
        tt.style.tip_labels = False

    # Edge styling
    tt.style.edge_colors = "#000000"
    tt.style.edge_widths = style.edge_width

    # Admixture edges styling + manual label handling
    admix_styled, label_info = style_admix_edges(admix, style)

    tt.draw(
        axes=axes,
        layout="r",
        use_edge_lengths=style.use_edge_lengths,
        tip_labels_align=style.show_tip_labels,
        admixture_edges=admix_styled,
    )

    # Manual admixture gamma labels (stacked in left gutter area inside panel)
    if label_info and style.suppress_admix_labels:
        label_x = x0 - 15
        label_y_start = y1 - 8
        for i, (label_text, col) in enumerate(label_info):
            if not label_text:
                continue
            label_y = label_y_start - (i * style.admix_label_offset_y)

            try:
                gamma_val = float(label_text)
                display_text = "~0.01" if gamma_val < 0.01 else f"{gamma_val:.2f}"
            except Exception:
                display_text = label_text

            canvas.text(
                label_x,
                label_y,
                display_text,
                style={
                    "fill": col,
                    "font-size": f"{style.admix_label_font_size}px",
                    "font-weight": "bold",
                    "text-anchor": "start",
                },
            )

    # Panel title
    cx = (x0 + x1) / 2
    canvas.text(
        cx,
        y0 - 10,
        title,
        style={
            "text-anchor": "middle",
            "font-size": style.title_font_size,
            "font-weight": "bold",
        },
    )


# ============================================================================
# Summary pages + elbow plot
# ============================================================================

def render_summary_pages(
    run_id: str,
    entries_by_k: Dict[int, List[Entry]],
    tmp_dir: Path,
    style: PlotStyle,
) -> List[Path]:
    page_w = int(style.page_width_in * style.dpi)
    page_h = int(style.page_height_in * style.dpi)

    all_networks: List[Entry] = []
    for k in sorted(entries_by_k):
        all_networks.extend(entries_by_k[k])

    if not all_networks:
        return []

    margin_x = 40
    margin_y_top = 60
    line_height = 14
    newick_font_size = 8
    header_font_size = 11
    title_font_size = 14

    max_chars_per_line = 140
    usable_height = page_h - margin_y_top - 40

    def estimate_lines(nwk: str) -> int:
        newick_lines = max(1, (len(nwk) // max_chars_per_line) + 1)
        return 2 + newick_lines

    max_lines_per_page = int(usable_height / line_height) - 2

    pages_content: List[List[Entry]] = []
    current_page: List[Entry] = []
    current_lines = 0

    for entry in all_networks:
        entry_lines = estimate_lines(entry[3])
        if current_lines + entry_lines > max_lines_per_page and current_page:
            pages_content.append(current_page)
            current_page = []
            current_lines = 0
        current_page.append(entry)
        current_lines += entry_lines

    if current_page:
        pages_content.append(current_page)

    saved_pages: List[Path] = []
    for p_idx, page_entries in enumerate(pages_content, start=1):
        canvas = toyplot.Canvas(width=page_w, height=page_h, style={"background-color": "white"})
        canvas.text(
            page_w / 2,
            30,
            f"{run_id} — Network strings (Page {p_idx} of {len(pages_content)})",
            style={"text-anchor": "middle", "font-size": title_font_size, "font-weight": "bold"},
        )

        y_pos = margin_y_top
        for (k, run, score, nwk) in page_entries:
            header = f"k={k}  |  {run}  |  score={score:.4f}"
            canvas.text(
                margin_x,
                y_pos,
                header,
                style={
                    "text-anchor": "start",
                    "font-size": header_font_size,
                    "font-weight": "bold",
                    "fill": "#333333",
                },
            )
            y_pos += line_height + 2

            remaining = nwk
            while remaining:
                if len(remaining) <= max_chars_per_line:
                    chunk = remaining
                    remaining = ""
                else:
                    break_idx = max_chars_per_line
                    for ch in [",", ")", "("]:
                        idx = remaining[:max_chars_per_line].rfind(ch)
                        if idx > max_chars_per_line // 2:
                            break_idx = idx + 1
                            break
                    chunk = remaining[:break_idx]
                    remaining = remaining[break_idx:]

                canvas.text(
                    margin_x + 10,
                    y_pos,
                    chunk,
                    style={
                        "text-anchor": "start",
                        "font-size": newick_font_size,
                        "font-family": "monospace",
                        "fill": "#555555",
                    },
                )
                y_pos += line_height

            y_pos += line_height  # spacing between entries

        page_path = tmp_dir / f"summary_page_{p_idx:03d}.pdf"
        toyplot_pdf.render(canvas, str(page_path))
        saved_pages.append(page_path)

    return saved_pages


def render_elbow_plot_page(
    run_id: str,
    entries_by_k: Dict[int, List[Entry]],
    tmp_dir: Path,
    style: PlotStyle,
    top_per_k: int = 5,
) -> Optional[Path]:
    page_w = int(style.page_width_in * style.dpi)
    page_h = int(style.page_height_in * style.dpi)

    k_values = sorted(entries_by_k.keys())
    if not k_values:
        return None

    # Determine maximum rank to plot (limited by what's available)
    max_rank = min(top_per_k, min(len(entries_by_k[k]) for k in k_values if entries_by_k[k]))
    if max_rank < 1:
        return None

    scores_by_rank: Dict[int, List[Optional[float]]] = {r: [] for r in range(1, max_rank + 1)}
    for r in range(1, max_rank + 1):
        for k in k_values:
            rows = entries_by_k[k]
            scores_by_rank[r].append(rows[r - 1][2] if len(rows) >= r else None)

    canvas = toyplot.Canvas(width=page_w, height=page_h, style={"background-color": "white"})
    canvas.text(
        page_w / 2,
        30,
        "Score vs. number of reticulations",
        style={"text-anchor": "middle", "font-size": 16, "font-weight": "bold"},
    )
    canvas.text(
        page_w / 2,
        48,
        run_id,
        style={"text-anchor": "middle", "font-size": 10, "fill": "#555555"},
    )

    plot_width = int(4.0 * style.dpi)
    plot_height = int(4.0 * style.dpi)
    plot_x0 = (page_w - plot_width) / 2 - 60
    plot_y0 = 85
    plot_x1 = plot_x0 + plot_width
    plot_y1 = plot_y0 + plot_height

    axes = canvas.cartesian(
        bounds=(plot_x0, plot_x1, plot_y0, plot_y1),
        xlabel="Number of reticulations (k)",
        ylabel="Log probability",
        margin=50,
    )

    axes.x.ticks.locator = toyplot.locator.Explicit(locations=k_values, labels=[str(k) for k in k_values])
    axes.x.label.style = {"font-size": "12px", "font-weight": "bold"}
    axes.y.label.style = {"font-size": "12px", "font-weight": "bold"}
    axes.x.ticks.labels.style = {"font-size": "10px"}
    axes.y.ticks.labels.style = {"font-size": "10px"}

    rank_colors = {
        1: "#1565C0",
        2: "#78909C",
        3: "#90A4AE",
        4: "#B0BEC5",
        5: "#CFD8DC",
    }

    rank1_line_width = 3.0
    rank1_point_size = 12
    other_line_width = 1.5
    other_point_size = 6

    # Plot ranks 2+ first (so rank 1 is on top)
    for rank in range(max_rank, 1, -1):
        scores = scores_by_rank[rank]
        valid_k = [k for k, s in zip(k_values, scores) if s is not None]
        valid_scores = [s for s in scores if s is not None]
        if not valid_k:
            continue
        color = rank_colors.get(rank, "#B0BEC5")
        axes.plot(valid_k, valid_scores, stroke_width=other_line_width, color=color, opacity=0.8)
        axes.scatterplot(valid_k, valid_scores, size=other_point_size, color=color, opacity=0.8)

    # Rank 1 last
    scores1 = scores_by_rank[1]
    valid_k1 = [k for k, s in zip(k_values, scores1) if s is not None]
    valid_scores1 = [s for s in scores1 if s is not None]
    if valid_k1:
        axes.plot(valid_k1, valid_scores1, stroke_width=rank1_line_width, color=rank_colors[1])
        axes.scatterplot(valid_k1, valid_scores1, size=rank1_point_size, color=rank_colors[1])

    # Legend right of plot
    legend_x = plot_x1 + 25
    legend_y_start = plot_y0 + 40
    legend_line_height = 22

    canvas.text(
        legend_x,
        legend_y_start - 20,
        "Rank",
        style={"font-size": "11px", "font-weight": "bold", "text-anchor": "start", "fill": "#333333"},
    )

    for rank in range(1, max_rank + 1):
        y_pos = legend_y_start + (rank - 1) * legend_line_height
        color = rank_colors.get(rank, "#B0BEC5")

        line_width = rank1_line_width if rank == 1 else other_line_width
        canvas.text(
            legend_x,
            y_pos,
            "—",
            style={"font-size": f"{int(line_width * 8)}px", "font-weight": "bold", "text-anchor": "start", "fill": color},
        )
        canvas.text(
            legend_x + 18,
            y_pos,
            "●",
            style={"font-size": "12px" if rank == 1 else "10px", "text-anchor": "start", "fill": color},
        )

        canvas.text(
            legend_x + 35,
            y_pos,
            ("Top 1" if rank == 1 else f"{rank}"),
            style={"font-size": "10px", "font-weight": "bold" if rank == 1 else "normal", "text-anchor": "start", "fill": "#333333"},
        )

    page_path = tmp_dir / "elbow_plot.pdf"
    toyplot_pdf.render(canvas, str(page_path))
    return page_path


# ============================================================================
# Grid pagination and rendering
# ============================================================================

@dataclass(frozen=True)
class GridRow:
    k: int
    start_rank: int   # 1-based
    entries: List[Entry]


def build_grid_rows(
    entries_by_k: Dict[int, List[Entry]],
    *,
    cols_per_row: int,
) -> List[GridRow]:
    rows: List[GridRow] = []
    for k in sorted(entries_by_k.keys()):
        entries = entries_by_k[k]
        for i in range(0, len(entries), cols_per_row):
            chunk = entries[i:i + cols_per_row]
            rows.append(GridRow(k=k, start_rank=i + 1, entries=chunk))
    return rows


def paginate_rows(grid_rows: List[GridRow], rows_per_page: int) -> List[List[GridRow]]:
    return [grid_rows[i:i + rows_per_page] for i in range(0, len(grid_rows), rows_per_page)]


def render_pages(
    *,
    run_id: str,
    entries_by_k: Dict[int, List[Entry]],
    sample_counts_by_k: Dict[int, int],
    out_pdf: Path,
    top_per_k: int,
    style: PlotStyle,
    admix_sort: str,
) -> None:
    page_w = int(style.page_width_in * style.dpi)
    page_h = int(style.page_height_in * style.dpi)

    grid_rows = build_grid_rows(entries_by_k, cols_per_row=style.cols_per_row)
    pages = paginate_rows(grid_rows, style.rows_per_page)

    tmp_dir = out_pdf.parent / "tmp_pages"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    saved_grid_pages: List[Path] = []
    LOG.info("Rendering grid pages: %d rows total -> %d pages", len(grid_rows), len(pages))

    for p_idx, page_rows in enumerate(pages, start=1):
        margin_x = 20
        margin_y_top = 40
        margin_y_bottom = 20

        grid_w = page_w - 2 * margin_x - style.right_label_gutter_px
        grid_h = page_h - margin_y_top - margin_y_bottom

        row_h = grid_h / style.rows_per_page
        cell_w = grid_w / style.cols_per_row

        canvas = toyplot.Canvas(width=page_w, height=page_h, style={"background-color": "white"})

        header = (
            f"{run_id} • Page {p_idx}/{len(pages)} • top {top_per_k} per k • "
            f"{style.cols_per_row} cols/row, {style.rows_per_page} rows/page"
        )
        canvas.text(
            page_w / 2,
            20,
            header,
            style={"text-anchor": "middle", "font-size": 14, "font-weight": "bold"},
        )

        for r in range(style.rows_per_page):
            if r >= len(page_rows):
                continue

            row = page_rows[r]
            k_val = row.k
            sample_count = sample_counts_by_k.get(k_val, 0)
            row_rank_start = row.start_rank
            row_rank_end = row.start_rank + len(row.entries) - 1

            canvas.text(
                margin_x + 5,
                margin_y_top + r * row_h + 18,
                f"k={k_val} (n={sample_count}) • ranks {row_rank_start}–{row_rank_end}",
                style={"text-anchor": "start", "font-size": 12, "font-weight": "bold"},
            )

            for c in range(style.cols_per_row):
                if c >= len(row.entries):
                    continue

                (k, run, score, nwk) = row.entries[c]
                rank = row.start_rank + c

                x0 = margin_x + c * cell_w + 40
                x1 = margin_x + (c + 1) * cell_w - 6
                y0 = margin_y_top + r * row_h + 40
                y1 = margin_y_top + (r + 1) * row_h - 10

                panel_title = f"{rank}. {run} • score={score:.3f}"

                draw_network_panel(
                    canvas,
                    x0,
                    x1,
                    y0,
                    y1,
                    title=panel_title,
                    nwk=nwk,
                    style=style,
                    admix_sort=admix_sort,
                )

        page_path = tmp_dir / f"page_{p_idx:03d}.pdf"
        toyplot_pdf.render(canvas, str(page_path))
        saved_grid_pages.append(page_path)
        LOG.info("Saved grid page: %s", page_path)

    # Extra pages
    summary_pages = render_summary_pages(run_id, entries_by_k, tmp_dir, style)
    elbow_page = render_elbow_plot_page(run_id, entries_by_k, tmp_dir, style, top_per_k=top_per_k)

    # Merge
    merger = PdfMerger()
    if elbow_page:
        merger.append(str(elbow_page))
    for p in saved_grid_pages:
        merger.append(str(p))
    for p in summary_pages:
        merger.append(str(p))
    merger.write(str(out_pdf))
    merger.close()

    LOG.info("Combined PDF written: %s", out_pdf)


# ============================================================================
# CLI
# ============================================================================

def build_arg_parser() -> argparse.ArgumentParser:
    epilog = f"""
Examples
--------
1) Plot all available k (from the orchestrator output folders), top 5 per k:
   python phylonet_mpl_plot_networks.py --config config.json --k all --top-per-k 5

2) Plot k=1 only, but show the top 200 networks:
   (will be auto-paginated: {MAX_COLS_PER_ROW} per row, {MAX_ROWS_PER_PAGE} rows per page)
   python phylonet_mpl_plot_networks.py --config config.json --k 1 --top-per-k 200

3) Enable Julia canonicalization and parallelize it across 8 workers:
   python phylonet_mpl_plot_networks.py --config config.json --k all --top-per-k 20 \\
       --canon-method julia_subprocess --julia-workers 8

Notes
-----
- Canonicalization affects only how networks are *rendered* (major-γ parent inline/backbone),
  and is optional. Use --canon-method none to skip Julia entirely.
- Parallelization is only applied to the Julia stage; plotting remains single-threaded.
"""
    ap = argparse.ArgumentParser(
        description=(
            "Plot top PhyloNet MPL networks per k into a single PDF.\n"
            f"Layout is hard-limited to {MAX_COLS_PER_ROW} columns per row and {MAX_ROWS_PER_PAGE} rows per page; "
            "large --top-per-k values are automatically paginated."
        ),
        formatter_class=argparse.RawTextHelpFormatter,
        epilog=epilog,
    )
    ap.add_argument("--config", required=True, help="Path to the SAME JSON config used for the orchestrator.")
    ap.add_argument("--k", default="all", help="k value (e.g. 2) or 'all' (default).")
    ap.add_argument("--top-per-k", type=int, default=5, help="How many top networks per k to plot.")
    ap.add_argument(
        "--rows-per-page",
        type=int,
        default=MAX_ROWS_PER_PAGE,
        help=f"Rows per PDF page (hard max={MAX_ROWS_PER_PAGE}).",
    )
    ap.add_argument(
        "--canon-method",
        choices=["none", "julia_subprocess"],
        default="julia_subprocess",
        help="Optional canonicalization: enforce major-γ parent inline/backbone.",
    )
    ap.add_argument(
        "--julia-exe",
        default="/home/yue/miniconda3/envs/julia/bin/julia",
        help="Julia executable path (only used for canon-method=julia_subprocess).",
    )
    ap.add_argument(
        "--julia-project",
        default=None,
        help="Optional JULIA_PROJECT path (only used for canon-method=julia_subprocess).",
    )
    ap.add_argument(
        "--julia-workers",
        type=int,
        default=1,
        help="Parallel workers for Julia canonicalization (default 1).",
    )
    ap.add_argument(
        "--julia-timeout",
        type=int,
        default=120,
        help="Timeout in seconds for each Julia canonicalization call (default 120).",
    )
    ap.add_argument(
        "--admix-sort",
        choices=["gamma", "recipient", "donor", "recipient_donor", "none"],
        default="gamma",
        help=(
            "How to sort admixture edges for consistent coloring:\n"
            "  gamma (highest first, default)\n"
            "  recipient (alphabetically by recipient clade)\n"
            "  donor (alphabetically by donor clade)\n"
            "  recipient_donor (recipient then donor)\n"
            "  none (original order)"
        ),
    )
    ap.add_argument("--log-level", default="INFO", choices=["DEBUG", "INFO", "WARNING", "ERROR"])
    return ap


def main() -> None:
    ap = build_arg_parser()
    args = ap.parse_args()

    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
    )

    if args.rows_per_page < 1 or args.rows_per_page > MAX_ROWS_PER_PAGE:
        _die(f"--rows-per-page must be between 1 and {MAX_ROWS_PER_PAGE} (requested {args.rows_per_page}).")
    if args.top_per_k < 1:
        _die("--top-per-k must be >= 1.")

    style = PlotStyle(
        rows_per_page=int(args.rows_per_page),
        cols_per_row=MAX_COLS_PER_ROW,
    )

    LOG.info("Starting phylonet_mpl_plot_networks")
    LOG.info("Config: %s", args.config)
    LOG.info("k: %s | top-per-k: %d", args.k, args.top_per_k)
    LOG.info("Layout: %d cols/row (fixed) | %d rows/page", style.cols_per_row, style.rows_per_page)
    LOG.info("Canon method: %s", args.canon_method)
    if args.canon_method == "julia_subprocess":
        LOG.info("Julia exe: %s", args.julia_exe)
        LOG.info("Julia project: %s", args.julia_project)
        LOG.info("Julia workers: %d | timeout: %ds", args.julia_workers, args.julia_timeout)

    cfg_path = Path(args.config).resolve()
    cfg = _read_json(cfg_path)
    paths = resolve_paths_from_cfg(cfg)

    LOG.info("Run ID: %s", paths.run_id)
    LOG.info("Output base: %s", paths.out_base)

    if not paths.out_base.is_dir():
        _die(f"Run output base does not exist (build+submit must run first): {paths.out_base}")

    # Choose k values
    if str(args.k).strip().lower() == "all":
        ks = list_available_k(paths.out_base)
        if not ks:
            _die(f"No maxretic_* folders found under: {paths.out_base}")
        LOG.info("Found k values: %s", ks)
    else:
        try:
            ks = [int(args.k)]
        except ValueError:
            _die(f"Invalid --k value: {args.k!r} (expected integer or 'all').")
        LOG.info("Using specified k value: %s", ks)

    # Collect entries by k and sample counts
    entries_by_k: Dict[int, List[Entry]] = {}
    sample_counts_by_k: Dict[int, int] = {}

    for k in ks:
        rows, total_count = collect_top_networks_for_k(paths.out_base, k, top_per_k=int(args.top_per_k))
        if not rows:
            LOG.warning("k=%s: no parsable successful runs found", k)
            continue
        entries_by_k[k] = rows
        sample_counts_by_k[k] = total_count
        LOG.info("k=%s: collected %d networks (from %d total)", k, len(rows), total_count)

    if not entries_by_k:
        _die("No parsable networks found in any requested k.")

    # Optional canonicalization (parallelizable, pre-pass)
    entries_by_k = canonicalize_entries_in_parallel(
        entries_by_k,
        canon_method=args.canon_method,
        julia_exe=args.julia_exe,
        julia_project=args.julia_project,
        julia_workers=int(args.julia_workers),
        julia_timeout_s=int(args.julia_timeout),
    )

    # Output path
    plots_dir = paths.out_base / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)
    out_pdf = plots_dir / f"{cfg_path.stem}-REPORT.pdf"

    LOG.info("Output PDF: %s", out_pdf)

    render_pages(
        run_id=paths.run_id,
        entries_by_k=entries_by_k,
        sample_counts_by_k=sample_counts_by_k,
        out_pdf=out_pdf,
        top_per_k=int(args.top_per_k),
        style=style,
        admix_sort=args.admix_sort,
    )

    LOG.info("Done. Output: %s", out_pdf)


if __name__ == "__main__":
    main()