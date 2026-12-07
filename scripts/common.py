"""Shared helpers for the squint-rdrp-study reproducible pipeline."""
import os
import shutil
from collections import defaultdict

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_DIR = os.path.join(REPO_ROOT, "data", "raw")
COHORT_DIR = os.path.join(REPO_ROOT, "data", "cohorts")
RESULTS_DIR = os.path.join(REPO_ROOT, "results")
TABLES_DIR = os.path.join(RESULTS_DIR, "tables")
ARCHIVES_DIR = os.path.join(RESULTS_DIR, "archives")
ISLANDS_DIR = os.path.join(RESULTS_DIR, "islands")
FIGURES_DIR = os.path.join(REPO_ROOT, "manuscript", "figures")
WORK_DIR = os.environ.get("SQUINT_RDRP_WORK", os.path.join(REPO_ROOT, ".work"))


def find_squint_bin() -> str:
    env_bin = os.environ.get("SQUINT_BIN")
    if env_bin and os.path.isfile(env_bin):
        return env_bin
    for cand in [
        os.path.join(REPO_ROOT, "..", "lab", "data", "rdrp_scan_exp", "bin", "squint_enh"),
        os.path.join(REPO_ROOT, "..", "lab", "code", "squint", "target", "release", "squint"),
        shutil.which("squint"),
    ]:
        if cand and os.path.isfile(cand):
            return os.path.abspath(cand)
    raise FileNotFoundError(
        "Could not locate `squint` binary. Build `squint` (PR #5 / f6288e1 or later) "
        "and set SQUINT_BIN=/path/to/squint."
    )


def read_fa(path: str):
    recs, h, ch = [], None, []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    recs.append((h, "".join(ch)))
                h, ch = line[1:].strip(), []
            else:
                ch.append(line)
    if h is not None:
        recs.append((h, "".join(ch)))
    return recs


def write_fa(path: str, recs):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for h, s in recs:
            f.write(f">{h}\n{s}\n")


def load_motif_db(motif_filenames):
    """Return dict[acc][motif_tag] -> ungapped uppercase motif sequence."""
    motifs = defaultdict(dict)
    for fn in motif_filenames:
        p = os.path.join(RAW_DIR, fn)
        if not os.path.exists(p):
            continue
        for h, s in read_fa(p):
            tok = h.split()[0]
            if "_-_" in tok:
                acc, mt = tok.split("_-_", 1)
            elif "_" in tok:
                acc, mt = tok.rsplit("_", 1)
            else:
                continue
            motifs[acc][mt] = s.replace("-", "").replace(".", "").upper()
    return motifs


def match_seq_to_motif_acc(seq_id: str, motifs_by_acc: dict):
    """Resolve cohort sequence ID (including Phylum_Order_ACC_... headers) to a Motif_db accession."""
    if seq_id in motifs_by_acc:
        return seq_id
    if "|" in seq_id:
        tail = seq_id.split("|", 1)[1]
        if tail in motifs_by_acc:
            return tail
    parts = seq_id.split("_")
    for k in range(len(parts)):
        if k + 1 < len(parts):
            cand2 = f"{parts[k]}_{parts[k+1]}"
            if cand2 in motifs_by_acc:
                return cand2
        if parts[k] in motifs_by_acc:
            return parts[k]
    return None


def parse_hnex_trees(hnex_path: str):
    """Parse component guide trees from a .hnex file -> {comp_id: (root_id, nodes, loc_to_name)}."""
    seqs_by_comp = {}
    trees = {}
    cur_comp = None
    with open(hnex_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("SEQ "):
                parts = {}
                for tok in s[4:].rstrip(";").split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        parts[k] = v.strip('"')
                cid = int(parts["comp"])
                seqs_by_comp.setdefault(cid, {})[int(parts["local"])] = parts["name"]
            elif s.startswith("COMP "):
                parts = {}
                for tok in s[5:].rstrip(";").split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        parts[k] = v.strip('"')
                cur_comp = int(parts["id"])
                trees[cur_comp] = [int(parts["root"]), {}]
            elif cur_comp is not None and s.startswith("NODE "):
                parts = {}
                for tok in s[5:].rstrip(";").split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        parts[k] = v.strip('"')
                nid = int(parts["id"])
                trees[cur_comp][1][nid] = {
                    "leaf": parts["leaf"] == "true",
                    "label": parts["label"],
                    "left": int(parts["left"]) if parts.get("left", "-") != "-" else None,
                    "right": int(parts["right"]) if parts.get("right", "-") != "-" else None,
                    "loc": int(parts["seq"]) if parts.get("seq", "-") != "-" else None,
                }
    return {
        cid: (root, nodes, seqs_by_comp.get(cid, {}))
        for cid, (root, nodes) in trees.items()
    }


def get_tree_leaves(nodes: dict, seqs: dict, nid: int):
    nd = nodes[nid]
    if nd["leaf"]:
        return [seqs[nd["loc"]]]
    return get_tree_leaves(nodes, seqs, nd["left"]) + get_tree_leaves(nodes, seqs, nd["right"])


def parse_eval_ref_line(stderr: str):
    """Parse Pair Precision, Recall, F1, Exact Column TC from SQUINT stderr."""
    for line in stderr.splitlines():
        if "Reference MSA Audit" in line and "Pair Precision=" in line:
            out = {}
            for key, label in [
                ("pair_precision", "Pair Precision="),
                ("pair_recall", "Recall="),
                ("pair_f1", "F1="),
                ("exact_col_tc", "Exact Column TC="),
            ]:
                if label in line:
                    frag = line.split(label, 1)[1].split()[0].rstrip("|,")
                    out[key] = float(frag)
            return out
    return None
