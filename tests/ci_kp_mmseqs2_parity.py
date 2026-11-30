#!/usr/bin/env python3
"""Differential parity and portability test suite for kp-mmseqs2 (HarrierCluster)."""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import subprocess
import tempfile
from pathlib import Path


def make_synthetic_fixtures(work: Path) -> tuple[Path, Path]:
    """Generate small synthetic protein and nucleotide FASTAs for CI."""
    aa = "ACDEFGHIKLMNPQRSTVWY"
    rng = random.Random(42)
    prot_fa = work / "synth_proteins.faa"
    dna_fa = work / "synth_dna.fa"
    codon_map = {
        "A": "GCT", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTT",
        "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
        "M": "ATG", "N": "AAT", "P": "CCG", "Q": "CAG", "R": "CGT",
        "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAT",
    }
    bases: list[str] = []
    with open(prot_fa, "w", encoding="utf-8") as pf, open(dna_fa, "w", encoding="utf-8") as df:
        for i in range(25):
            seq = "M" + "".join(rng.choice(aa) for _ in range(119))
            bases.append(seq)
            pf.write(f">prot_{i}\n{seq}\n")
            # Near-identical homolog for clustering
            mut = list(seq)
            for p in (10, 40, 80):
                mut[p] = aa[(aa.index(mut[p]) + 1) % len(aa)]
            pf.write(f">prot_{i}_hom\n{''.join(mut)}\n")
            dna = "".join(codon_map[c] for c in seq)
            df.write(f">gene_{i}\n{dna}\n")
    return prot_fa, dna_fa


def make_dna_query_slices(dna_fa: Path, out_fa: Path, max_seqs: int = 20, slice_len: int = 600) -> None:
    recs: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    with open(dna_fa, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        recs.append((name, "".join(chunks).upper()))

    with open(out_fa, "w", encoding="utf-8") as out:
        written = 0
        for rec_name, seq in recs:
            if len(seq) <= slice_len:
                out.write(f">{rec_name}_s0\n{seq}\n")
                written += 1
            else:
                step = max(slice_len, len(seq) // max(1, max_seqs))
                for pos in range(0, len(seq) - slice_len + 1, step):
                    out.write(f">{rec_name}_pos{pos}\n{seq[pos : pos + slice_len]}\n")
                    written += 1
                    if written >= max_seqs:
                        break
            if written >= max_seqs:
                break


def canonical_lines(path: Path) -> list[str]:
    return sorted(line for line in path.read_text(encoding="utf-8").splitlines() if line.strip())


def run_cmd(cmd: list[str]) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout[-1500:]}\nSTDERR:\n{proc.stderr[-1500:]}"
        )
    return proc


def run_all_workflows(
    bin_prefix: list[str],
    prot_fa: Path,
    dna_fa: Path,
    dna_q: Path,
    work: Path,
    tag: str,
    threads: int,
    use_budget: bool,
    nucl_k: int | None = None,
) -> dict[str, list[str]]:
    b_args = ["--memory-budget", "2G"] if use_budget else []
    out_dir = work / tag
    out_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, list[str]] = {}

    # 1. Protein-vs-protein easy-search
    p_m8 = out_dir / "prot_search.m8"
    p_tmp = out_dir / "tmp_prot"
    proc = run_cmd([*bin_prefix, *b_args, "easy-search", str(prot_fa), str(prot_fa), str(p_m8), str(p_tmp), "--threads", str(threads), "-v", "1"])
    if use_budget:
        assert "[kp-mmseqs2] advisory budget=" in proc.stderr
    results["prot_search"] = canonical_lines(p_m8)

    # 2. Translated DNA-vs-protein easy-search
    t_m8 = out_dir / "trans_search.m8"
    t_tmp = out_dir / "tmp_trans"
    run_cmd([*bin_prefix, *b_args, "easy-search", str(dna_fa), str(prot_fa), str(t_m8), str(t_tmp), "--threads", str(threads), "-v", "1"])
    results["translated_search"] = canonical_lines(t_m8)

    # 3. Nucleotide-vs-nucleotide easy-search (--search-type 3)
    n_m8 = out_dir / "nucl_search.m8"
    n_tmp = out_dir / "tmp_nucl"
    nucl_extra = ["-k", str(nucl_k)] if (nucl_k is not None and not use_budget) else []
    n_proc = run_cmd([*bin_prefix, *b_args, "easy-search", str(dna_q), str(dna_fa), str(n_m8), str(n_tmp), "--search-type", "3", *nucl_extra, "--threads", str(threads), "-v", "1"])
    if use_budget:
        assert "-k 13" in n_proc.stderr, f"Expected auto -k 13 under 2G budget for nucl search, got: {n_proc.stderr}"
    results["nucl_search"] = canonical_lines(n_m8)

    # 4. Protein clustering easy-linclust
    c_pref = out_dir / "linclust_res"
    c_tmp = out_dir / "tmp_linclust"
    run_cmd([*bin_prefix, *b_args, "easy-linclust", str(prot_fa), str(c_pref), str(c_tmp), "--min-seq-id", "0.5", "--threads", str(threads), "-v", "1"])
    results["easy_linclust_tsv"] = canonical_lines(Path(f"{c_pref}_cluster.tsv"))

    return results


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity test for kp-mmseqs2.")
    parser.add_argument("--dist-dir", type=Path, required=True)
    parser.add_argument("--stock-mmseqs", type=Path, default=None)
    parser.add_argument("--proteins", type=Path, default=None)
    parser.add_argument("--dna", type=Path, default=None)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    kp_bin = args.dist_dir / "kp-mmseqs2"
    if not kp_bin.exists():
        raise FileNotFoundError(f"Missing kp-mmseqs2 wrapper: {kp_bin}")

    doc_proc = run_cmd([str(kp_bin), "--doctor-json"])
    doc = json.loads(doc_proc.stdout)
    assert doc["binary_present"] is True, f"--doctor failed: {doc}"
    ver_proc = run_cmd([str(kp_bin), "--version"])
    assert "kp-mmseqs2" in ver_proc.stdout

    with tempfile.TemporaryDirectory(prefix="kp_mmseqs2_parity_") as tmp:
        work = Path(tmp)
        if args.proteins and args.proteins.exists() and args.dna and args.dna.exists():
            prot_fa = args.proteins
            dna_fa = args.dna
            fixture_label = f"{prot_fa.name} + {dna_fa.name}"
        else:
            prot_fa, dna_fa = make_synthetic_fixtures(work)
            fixture_label = "synthetic_50prot_25dna"

        dna_q = work / "dna_queries.fa"
        make_dna_query_slices(dna_fa, dna_q)

        # Match -k 13 on bare nucleotide run so 2G budget auto -k 13 compares 0-diff cleanly
        # while avoiding 8 GiB allocation on 7-14 GiB CI runners.
        kp_bare = run_all_workflows([str(kp_bin)], prot_fa, dna_fa, dna_q, work, "kp_bare", args.threads, use_budget=False, nucl_k=13)
        kp_budget = run_all_workflows([str(kp_bin)], prot_fa, dna_fa, dna_q, work, "kp_budget", args.threads, use_budget=True)

        for key in ("prot_search", "translated_search", "nucl_search", "easy_linclust_tsv"):
            assert len(kp_bare[key]) > 0, f"Empty output for {key}"
            assert kp_bare[key] == kp_budget[key], f"Budget parity diff in {key}"

        stock_compared = False
        stock_diffs: dict[str, int] = {}
        if args.stock_mmseqs is not None and args.stock_mmseqs.exists():
            stock_compared = True
            stock_res = run_all_workflows([str(args.stock_mmseqs)], prot_fa, dna_fa, dna_q, work, "stock", args.threads, use_budget=False, nucl_k=13)
            for key in ("prot_search", "translated_search", "nucl_search", "easy_linclust_tsv"):
                if stock_res[key] != kp_bare[key]:
                    diff_ct = len(set(stock_res[key]) ^ set(kp_bare[key]))
                    stock_diffs[key] = diff_ct
                else:
                    stock_diffs[key] = 0
            assert all(v == 0 for v in stock_diffs.values()), f"Stock MMseqs2 parity diffs: {stock_diffs}"

        summary = {
            "status": "PASS",
            "fixture": fixture_label,
            "counts": {k: len(v) for k, v in kp_bare.items()},
            "sha256": {k: hashlib.sha256("\n".join(v).encode()).hexdigest() for k, v in kp_bare.items()},
            "memory_budget_2G_exact_parity": True,
            "stock_compared": stock_compared,
            "stock_diffs": stock_diffs,
            "doctor": doc,
        }
        print(json.dumps(summary, indent=2))
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
