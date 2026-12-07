"""Shared helpers, clustering metrics, controlled MSA evaluation, and Motif DB loader for squint-rdrp-study v2."""
import math
import os
import platform
import re
import shutil
import subprocess
from collections import Counter, defaultdict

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


def find_mafft_bin() -> str:
    env_bin = os.environ.get("MAFFT_BIN")
    if env_bin and os.path.isfile(env_bin):
        return env_bin
    for cand in [
        os.path.join(WORK_DIR, "mafft_install", "bin", "mafft"),
        os.path.join(REPO_ROOT, ".work", "mafft_install", "bin", "mafft"),
        shutil.which("mafft"),
    ]:
        if cand and os.path.isfile(cand):
            return os.path.abspath(cand)
    raise FileNotFoundError("Could not locate `mafft` binary. Install MAFFT or set MAFFT_BIN.")


def collect_provenance() -> dict:
    prov = {
        "os": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "python_version": platform.python_version(),
        "squint_threads": int(os.environ.get("SQUINT_THREADS", "8")),
    }
    try:
        sq = find_squint_bin()
        prov["squint_bin"] = os.path.basename(sq)
        repo_sq = os.path.abspath(os.path.join(REPO_ROOT, "..", "lab", "code", "squint"))
        if os.path.isdir(os.path.join(repo_sq, ".git")):
            sha = subprocess.check_output(
                ["git", "-C", repo_sq, "rev-parse", "pr/5-alignable-islands-feature"],
                text=True, stderr=subprocess.DEVNULL,
            ).strip()
            prov["squint_pr5_commit"] = sha
    except Exception:
        pass
    try:
        mf = find_mafft_bin()
        r = subprocess.run([mf, "--version"], capture_output=True, text=True)
        prov["mafft_version"] = (r.stderr or r.stdout).strip().splitlines()[0]
    except Exception:
        pass
    return prov


def sanitize_fasta_id(raw_header: str) -> str:
    """Strip UTF-8 BOM and replace whitespace with '_' so SQUINT's whitespace-delimited ID parser
    never collides distinct metagenomic sequence headers like 'Sichuan narna-like virus 48' vs '19'."""
    h = raw_header.lstrip("\ufeff").strip()
    h = re.sub(r"\s+", "_", h)
    # Remove any stray characters that break Nexus/Newick quoting (keep alnum and safe punctuation)
    h = re.sub(r"[;,\(\)\[\]\"']", "_", h)
    return h


def read_fa(path: str):
    recs, h, ch = [], None, []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.lstrip("\ufeff").strip()
            if not line:
                continue
            if line.startswith(">"):
                if h is not None:
                    recs.append((h, "".join(ch)))
                h, ch = line[1:].lstrip("\ufeff").strip(), []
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


def mask_terminal_x_as_gaps(aligned_seq: str) -> str:
    """Replace leading/trailing X (ignoring '-' and '.') with '-' while keeping internal X intact."""
    chars = list(aligned_seq.upper())
    has_non_x = any(c not in ("-", ".", "X") for c in chars)
    if not has_non_x:
        return "".join(chars)
    for i, c in enumerate(chars):
        if c in ("-", "."):
            continue
        if c == "X":
            chars[i] = "-"
        else:
            break
    for i in range(len(chars) - 1, -1, -1):
        c = chars[i]
        if c in ("-", "."):
            continue
        if c == "X":
            chars[i] = "-"
        else:
            break
    return "".join(chars)


def load_motif_db(motif_filenames):
    """Fixed Motif_db loader: strips UTF-8 BOM and splits on '_-_' across the FULL FASTA header
    (preserving space-containing virus names that were previously dropped by h.split()[0]).
    Returns (motifs_by_key, stats_dict).
    """
    motifs = defaultdict(dict)
    total_records = 0
    parsed_records = 0
    for fn in motif_filenames:
        p = os.path.join(RAW_DIR, fn)
        if not os.path.exists(p):
            continue
        for h, s in read_fa(p):
            total_records += 1
            h_clean = h.lstrip("\ufeff").strip()
            mseq = s.replace("-", "").replace(".", "").upper()
            if not mseq:
                continue
            # Standard Motif_db format: "<seq_id_or_virus_name>_-_Amotif <optional description>"
            m = re.search(r"_-_(Amotif|Bmotif|Cmotif)\b", h_clean)
            if m:
                prefix = h_clean[: m.start()].strip()
                mtag = m.group(1)
            else:
                # Fallback for any underscore-only tag
                m2 = re.search(r"_(Amotif|Bmotif|Cmotif)\b", h_clean)
                if not m2:
                    continue
                prefix = h_clean[: m2.start()].strip()
                mtag = m2.group(1)
            parsed_records += 1
            # Index under sanitized full prefix AND raw prefix AND first token (if accession-like)
            san = sanitize_fasta_id(prefix)
            motifs[san][mtag] = mseq
            motifs[prefix][mtag] = mseq
            tok0 = prefix.split()[0]
            if tok0 and (tok0[0].isalpha() and any(ch.isdigit() for ch in tok0)):
                motifs[tok0][mtag] = mseq
    return motifs, {"total_records": total_records, "parsed_records": parsed_records}


def match_seq_to_motif_acc(seq_id: str, motifs_by_acc: dict):
    """Resolve cohort sanitized sequence ID to its Motif_db entry."""
    sid = seq_id.lstrip("\ufeff").strip()
    if sid in motifs_by_acc:
        return sid
    if "|" in sid:
        tail = sid.split("|", 1)[1]
        if tail in motifs_by_acc:
            return tail
    # Try stripping leading Phylum_Order_ prefix (e.g., Duplornaviricota_Reovirales_<ACC>_...)
    parts = sid.split("_")
    # Try progressively shorter suffixes & accession tokens
    for k in range(len(parts)):
        suf = "_".join(parts[k:])
        if suf in motifs_by_acc:
            return suf
    for k in range(len(parts)):
        if k + 1 < len(parts):
            cand2 = f"{parts[k]}_{parts[k+1]}"
            if cand2 in motifs_by_acc:
                return cand2
        if parts[k] in motifs_by_acc and any(ch.isdigit() for ch in parts[k]):
            return parts[k]
    # Try prefix match up to virus name before annotation
    for k in range(len(parts), 1, -1):
        pref = "_".join(parts[:k])
        if pref in motifs_by_acc:
            return pref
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


# ---------------------------------------------------------------------------
# Exact Clustering Evaluation Metrics (Purity, ARI, NMI, Homogeneity, Completeness, V-measure)
# ---------------------------------------------------------------------------
def clustering_metrics(true_labels: list, pred_labels: list) -> dict:
    assert len(true_labels) == len(pred_labels)
    n = len(true_labels)
    if n == 0:
        return {"purity": 0.0, "ari": 0.0, "nmi": 0.0, "homogeneity": 0.0, "completeness": 0.0, "v_measure": 0.0}

    contingency = defaultdict(Counter)
    true_cnt = Counter(true_labels)
    pred_cnt = Counter(pred_labels)
    for t, p in zip(true_labels, pred_labels):
        contingency[p][t] += 1

    # Purity
    pure = sum(cnt.most_common(1)[0][1] for cnt in contingency.values())
    purity = pure / n

    # Adjusted Rand Index (Hubert & Arabie 1985)
    def comb2(k):
        return k * (k - 1) / 2.0

    sum_comb_ij = sum(comb2(nij) for cnt in contingency.values() for nij in cnt.values())
    sum_comb_i = sum(comb2(ni) for ni in true_cnt.values())
    sum_comb_j = sum(comb2(nj) for nj in pred_cnt.values())
    tot_comb = comb2(n)
    if tot_comb == 0:
        ari = 1.0
    else:
        expected = sum_comb_i * sum_comb_j / tot_comb
        max_idx = 0.5 * (sum_comb_i + sum_comb_j)
        denom = max_idx - expected
        ari = (sum_comb_ij - expected) / denom if abs(denom) > 1e-12 else (1.0 if sum_comb_ij == expected else 0.0)

    # Entropies & Mutual Information (in nats)
    h_t = -sum((v / n) * math.log(v / n) for v in true_cnt.values() if v > 0)
    h_p = -sum((v / n) * math.log(v / n) for v in pred_cnt.values() if v > 0)
    mi = 0.0
    for p, cnt in contingency.items():
        np_ = pred_cnt[p]
        for t, nij in cnt.items():
            if nij > 0:
                mi += (nij / n) * math.log((n * nij) / (np_ * true_cnt[t]))
    mi = max(0.0, mi)

    homogeneity = (mi / h_t) if h_t > 1e-12 else 1.0
    completeness = (mi / h_p) if h_p > 1e-12 else 1.0
    v_measure = (
        2.0 * homogeneity * completeness / (homogeneity + completeness)
        if (homogeneity + completeness) > 1e-12
        else 0.0
    )
    nmi = (2.0 * mi / (h_t + h_p)) if (h_t + h_p) > 1e-12 else 1.0

    return {
        "purity_pct": round(100.0 * purity, 2),
        "ari": round(ari, 4),
        "nmi": round(nmi, 4),
        "homogeneity": round(homogeneity, 4),
        "completeness": round(completeness, 4),
        "v_measure": round(v_measure, 4),
    }


# ---------------------------------------------------------------------------
# Controlled Common-Reference MSA Evaluator (exact homologous pairs & TC)
# ---------------------------------------------------------------------------
def eval_msa_against_masked_ref(ref_msa: dict, pred_msa: dict, strip_pred_terminal_x: bool = False) -> dict:
    """Score ANY predicted MSA against a fixed terminal-X-masked reference MSA on the EXACT SAME
    homologous residue-pair denominator (eliminating reference-masking denominator confounds!).
    If `strip_pred_terminal_x` is True (used when evaluating a raw-padded SQUINT alignment against
    the masked reference), leading/trailing X characters in each predicted sequence are excluded
    from residue indexing so coordinates align 1-to-1 with the masked reference.
    """
    common_ids = sorted(set(ref_msa) & set(pred_msa))
    if len(common_ids) < 2:
        return None

    def extract_col_map(aln_dict, mask_x: bool):
        # For each sequence, map 0-based ungapped residue index -> alignment column index
        # Also return per-column tuple of residue indices for exact TC
        n_cols = len(aln_dict[common_ids[0]])
        pos_to_col = {}
        col_profiles = [{} for _ in range(n_cols)]
        for sid in common_ids:
            seq = mask_terminal_x_as_gaps(aln_dict[sid]) if mask_x else aln_dict[sid].upper()
            p_map = {}
            r_idx = 0
            for ci, ch in enumerate(seq):
                if ch not in ("-", ".", "?", "*"):
                    p_map[r_idx] = ci
                    col_profiles[ci][sid] = r_idx
                    r_idx += 1
            pos_to_col[sid] = p_map
        return pos_to_col, col_profiles

    ref_pos, ref_cols = extract_col_map(ref_msa, mask_x=True)
    pred_pos, pred_cols = extract_col_map(pred_msa, mask_x=strip_pred_terminal_x)

    # Verify identical ungapped lengths per sequence
    for sid in common_ids:
        if len(ref_pos[sid]) != len(pred_pos[sid]):
            raise ValueError(
                f"Residue count mismatch for {sid}: ref={len(ref_pos[sid])} vs pred={len(pred_pos[sid])}"
            )

    # Build homologous pair sets via column grouping (O(N^2 * L) -> fast with column buckets)
    ref_pair_count = 0
    pred_pair_count = 0
    matched_pair_count = 0

    # Index predicted column of every (sid, r_idx)
    # Two residues (i, r_i) and (j, r_j) in the same ref column match iff pred_pos[i][r_i] == pred_pos[j][r_j]
    for col in ref_cols:
        if len(col) < 2:
            continue
        items = list(col.items())
        k = len(items)
        ref_pair_count += k * (k - 1) // 2
        pred_col_counts = Counter(pred_pos[sid][r_idx] for sid, r_idx in items)
        for cnt in pred_col_counts.values():
            if cnt >= 2:
                matched_pair_count += cnt * (cnt - 1) // 2

    for col in pred_cols:
        k = len(col)
        if k >= 2:
            pred_pair_count += k * (k - 1) // 2

    prec = matched_pair_count / max(1, pred_pair_count)
    rec = matched_pair_count / max(1, ref_pair_count)
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0

    # Exact Column Total-Column (TC) score on non-trivial reference columns (>=2 aligned residues)
    pred_col_sets = set()
    for col in pred_cols:
        if len(col) >= 2:
            pred_col_sets.add(frozenset(col.items()))
    ref_nontriv = 0
    tc_hits = 0
    for col in ref_cols:
        if len(col) >= 2:
            ref_nontriv += 1
            if frozenset(col.items()) in pred_col_sets:
                tc_hits += 1
    tc = tc_hits / max(1, ref_nontriv)

    return {
        "pair_precision": round(prec, 4),
        "pair_recall": round(rec, 4),
        "pair_f1": round(f1, 4),
        "exact_col_tc": round(tc, 4),
        "ref_pairs": ref_pair_count,
        "pred_pairs": pred_pair_count,
    }


def col_entropy_bits(col_chars, miller_madow: bool = False) -> float:
    """Column Shannon entropy in bits, with optional Miller-Madow finite-sample bias correction."""
    aa = [c for c in col_chars if c not in ("-", ".", "X", "?")]
    if not aa:
        return 0.0
    n = len(aa)
    cnt = Counter(aa)
    h = -sum((v / n) * math.log2(v / n) for v in cnt.values())
    if miller_madow and n > 1:
        k_obs = len(cnt)
        h += (k_obs - 1) / (2.0 * n * math.log(2.0))
    return h
