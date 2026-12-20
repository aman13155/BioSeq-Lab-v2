"""
Compare BioSeq Lab's calculations with independent software on a fixed, reproducible test set.

Reference tools
  EMBOSS: getorf (ORFs), transeq (translation), revseq (reverse complement), compseq (base counts),
          fuzznuc (restriction-site patterns), newcpgreport (CpG islands)
  primer3-py: nearest-neighbour melting temperature (SantaLucia 1998 parameters)

Run (Linux or WSL, from the project folder):
    sudo apt-get install emboss          # or: conda install -c bioconda emboss
    pip install primer3-py biopython
    python validation/compare_tools.py

The test set is generated from a fixed random seed and saved to validation/testset/, so anyone can
repeat the comparison. Results are printed and saved to validation/results.json.
"""
from __future__ import annotations

import json
import random
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from Bio import Restriction  # noqa: E402

from app import dna, pipeline  # noqa: E402

SEED = 20261211
OUT = Path(__file__).resolve().parent
ENZYMES = {name: getattr(Restriction, name) for name in dna.ENZYMES}


# ---------------------------------------------------------------- test set
def rand_seq(n: int, gc: float, rng: random.Random) -> str:
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=w, k=n))


def plant_sites(seq: str, rng: random.Random) -> str:
    s = list(seq)
    for name in rng.sample(list(ENZYMES), 6):
        site = str(ENZYMES[name].site)
        for _ in range(rng.randint(1, 3)):
            pos = rng.randint(0, len(s) - len(site))
            s[pos : pos + len(site)] = site
    return "".join(s)


def build_testset(rng: random.Random) -> dict:
    general = {}
    lengths, gcs = [800, 1500, 3000, 6000], [0.35, 0.45, 0.55, 0.65, 0.70]
    for i in range(40):
        s = rand_seq(lengths[i % 4], gcs[i % 5], rng)
        general[f"g{i + 1:03d}"] = plant_sites(s, rng)
    islands, truth = {}, {}
    for i in range(10):  # AT-rich flanks around a GC-rich island whose position is known
        left, mid, right = rng.randint(300, 800), rng.randint(600, 1500), rng.randint(300, 800)
        name = f"c{i + 1:03d}"
        islands[name] = rand_seq(left, 0.32, rng) + rand_seq(mid, rng.choice([0.62, 0.68, 0.74]), rng) + rand_seq(right, 0.32, rng)
        truth[name] = (left + 1, left + mid)
    oligos = {f"o{i + 1:03d}": rand_seq(rng.randint(18, 30), rng.choice([0.35, 0.45, 0.5, 0.55, 0.65]), rng) for i in range(30)}
    return {"general": general, "islands": islands, "oligos": oligos, "truth": truth}


def write_fasta(path: Path, seqs: dict) -> None:
    with open(path, "w") as fh:
        for k, v in seqs.items():
            fh.write(f">{k}\n" + "\n".join(v[i : i + 60] for i in range(0, len(v), 60)) + "\n")


def need(tool: str) -> None:
    if not shutil.which(tool):
        sys.exit(f"{tool} not found. Install EMBOSS first (see the top of this file).")


def run(cmd: list) -> None:
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def read_fasta(path: Path) -> dict:
    out, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        elif name:
            out[name] += line.strip()
    return out


# ---------------------------------------------------------------- comparisons
def cmp_counts(seqs, tmp):
    ok = 0
    for k, s in seqs.items():
        f = tmp / f"{k}.fa"
        write_fasta(f, {k: s})
        run(["compseq", "-sequence", str(f), "-word", "1", "-outfile", str(tmp / "cs.txt"), "-auto"])
        ref = {m.group(1): int(m.group(2)) for m in re.finditer(r"^([ACGT])\t(\d+)", open(tmp / "cs.txt").read(), re.M)}
        mine = dna.calculate(s)["counts"]
        ok += all(ref.get(b, 0) == mine[b] for b in "ACGT")
    return {"tool": "EMBOSS compseq", "what": "base counts (A, C, G, T)", "n": len(seqs), "agree": ok}


def cmp_revcomp(seqs, tmp):
    f = tmp / "all.fa"; write_fasta(f, seqs)
    run(["revseq", "-sequence", str(f), "-outseq", str(tmp / "rc.fa"), "-auto"])
    ref = read_fasta(tmp / "rc.fa")
    ok = sum(ref[k].upper() == dna.calculate(s)["reverse_complement"]["seq"] for k, s in seqs.items())
    return {"tool": "EMBOSS revseq", "what": "reverse complement (exact string)", "n": len(seqs), "agree": ok}


def cmp_translation(seqs, tmp):
    """EMBOSS differs in two conventions: it also translates a trailing partial codon (giving X or an unambiguous residue), and it numbers the
    reverse frames from the codon grid of the forward frames. So compare the SET of six translations
    (after removing that trailing X); the frame labels are a naming difference only."""
    f = tmp / "all.fa"; write_fasta(f, seqs)
    run(["transeq", "-sequence", str(f), "-frame", "6", "-outseq", str(tmp / "tr.fa"), "-auto"])
    ref = read_fasta(tmp / "tr.fa")
    ok_set = ok_label = 0
    for k, s in seqs.items():
        mine = {f["frame"].replace("\u2212", "-"): f["seq"] for f in dna.calculate(s)["translation"]}
        theirs = []
        mine_values = set(mine.values())
        for i in range(1, 7):
            t = ref[f"{k}_{i}"].upper()
            if t not in mine_values and t[:-1] in mine_values:  # EMBOSS also translates a trailing partial codon
                t = t[:-1]
            theirs.append(t)
        ok_set += sorted(theirs) == sorted(mine.values())
        order = ["+1", "+2", "+3", "-1", "-2", "-3"]
        ok_label += all(theirs[i] == mine[order[i]] for i in range(6))
    return {"tool": "EMBOSS transeq", "what": "six-frame translation: identical set of six proteins (EMBOSS's extra residue for a trailing partial codon ignored)",
            "n": len(seqs), "agree": ok_set, "same_frame_labels": ok_label}


def cmp_orfs(seqs, tmp, min_len=100):
    """getorf reports ORF coordinates and applies -minsize WITHOUT the stop codon, BioSeq Lab includes the stop
    codon in both. So run getorf with -minsize (min_len - 3) and add the stop codon back to its coordinates.
    getorf also reports ORFs that run off the end of the sequence; BioSeq Lab reports only ORFs with a stop codon,
    so those are counted but not compared."""
    f = tmp / "all.fa"; write_fasta(f, seqs)
    run(["getorf", "-sequence", str(f), "-outseq", str(tmp / "orf.fa"), "-minsize", str(min_len - 3), "-find", "3", "-auto"])
    ref = {k: set() for k in seqs}
    unterminated = 0
    for line in open(tmp / "orf.fa"):
        if line.startswith(">"):
            m = re.match(r">(\S+)_\d+ \[(\d+) - (\d+)\]( \(REVERSE SENSE\))?", line)
            name, a, b, rev = m.group(1), int(m.group(2)), int(m.group(3)), bool(m.group(4))
            lo, hi = min(a, b), max(a, b)
            if rev:
                lo -= 3
            else:
                hi += 3
            if lo < 1 or hi > len(seqs[name]):  # runs off the sequence end: no stop codon, not reported by BioSeq Lab
                unterminated += 1
                continue
            ref[name].add((lo, hi, -1 if rev else 1))
    ok = n_ref = n_mine = n_both = 0
    detail = []
    for k, s in seqs.items():
        mine = {(o["start"], o["end"], o["strand"]) for o in pipeline.find_orfs(s, min_len, limit=10**6)["orfs"]}
        n_ref += len(ref[k]); n_mine += len(mine); n_both += len(ref[k] & mine)
        ok += ref[k] == mine
        if ref[k] != mine and len(detail) < 6:
            detail.append({"seq": k, "only_getorf": sorted(ref[k] - mine)[:3], "only_bioseq": sorted(mine - ref[k])[:3]})
    return {"tool": "EMBOSS getorf (-find 3, ATG start)", "what": f"ORFs >= {min_len} nt incl. stop: identical set per sequence",
            "n": len(seqs), "agree": ok, "orfs_getorf_with_stop": n_ref, "orfs_bioseq": n_mine, "orfs_in_both": n_both,
            "getorf_unterminated_orfs_not_compared": unterminated, "mismatches": detail}


def cmp_restriction(seqs, tmp):
    f = tmp / "all.fa"; write_fasta(f, seqs)
    ref = {name: {k: [] for k in seqs} for name in ENZYMES}
    for name, enz in ENZYMES.items():
        run(["fuzznuc", "-sequence", str(f), "-pattern", str(enz.site), "-complement", "N", "-outfile", str(tmp / "fz.gff"), "-rformat", "gff", "-auto"])
        for line in open(tmp / "fz.gff"):
            if line.strip() and not line.startswith("#"):
                p = line.split("\t")
                ref[name][p[0]].append(int(p[3]))
    ok = total = sites = 0
    detail = []
    for k, s in seqs.items():
        for r in dna.calculate(s)["restriction"]:
            enz = ENZYMES[r["enzyme"]]
            mine = sorted(p - enz.fst5 for p in r["positions"])  # cut position -> recognition start
            theirs = sorted(ref[r["enzyme"]][k])
            total += 1; sites += len(theirs)
            ok += mine == theirs
            if mine != theirs and len(detail) < 6:
                detail.append({"seq": k, "enzyme": r["enzyme"], "bioseq": mine[:5], "fuzznuc": theirs[:5]})
    return {"tool": "EMBOSS fuzznuc", "what": "restriction sites, 20 enzymes: identical positions", "n": total, "agree": ok,
            "sites_found": sites, "mismatches": detail}


def parse_cpg(path: Path) -> dict:
    out, cur = {}, None
    for line in open(path):
        m = re.match(r"ID\s+(\S+)", line)
        if m:
            cur = m.group(1); out[cur] = []
        m = re.match(r"FT\s+CpG island\s+(\d+)\.\.(\d+)", line)
        if m and cur:
            out[cur].append((int(m.group(1)), int(m.group(2))))
    return out


def cmp_cpg(seqs, tmp, truth):
    f = tmp / "all.fa"; write_fasta(f, seqs)
    run(["newcpgreport", "-sequence", str(f), "-outfile", str(tmp / "cpg.txt"), "-window", "200", "-minlen", "500",
         "-minpc", "55", "-minoe", "0.65", "-auto"])
    ref = parse_cpg(tmp / "cpg.txt")
    presence = inter = union = 0
    err_mine, err_ref = [], []
    detail = []
    for k, s in seqs.items():
        mine = [(i["start"], i["end"]) for i in dna.calculate(s)["cpg_islands"]]
        theirs = ref.get(k, [])
        presence += bool(mine) == bool(theirs)
        a = {x for lo, hi in mine for x in range(lo, hi + 1)}; b = {x for lo, hi in theirs for x in range(lo, hi + 1)}
        inter += len(a & b); union += len(a | b)
        if k in truth:
            t0, t1 = truth[k]
            for found, errs in ((mine, err_mine), (theirs, err_ref)):
                if found:
                    lo, hi = max(found, key=lambda x: x[1] - x[0])  # the largest island
                    errs.append((abs(lo - t0), abs(hi - t1)))
            if len(detail) < 4:
                detail.append({"seq": k, "planted": truth[k], "bioseq": mine, "newcpgreport": theirs})
    mean = lambda v: round(statistics.mean(v), 1) if v else None
    return {"tool": "EMBOSS newcpgreport (same thresholds)", "what": "CpG islands: island present/absent per sequence",
            "n": len(seqs), "agree": presence, "base_overlap_jaccard": round(inter / union, 3) if union else None,
            "bioseq_mean_boundary_error_bp_vs_planted": {"start": mean([e[0] for e in err_mine]), "end": mean([e[1] for e in err_mine]), "n": len(err_mine)},
            "newcpgreport_mean_boundary_error_bp_vs_planted": {"start": mean([e[0] for e in err_ref]), "end": mean([e[1] for e in err_ref]), "n": len(err_ref)},
            "examples": detail}


def cmp_tm(oligos):
    """BioSeq Lab treats 250 nM as primer in EXCESS over its target (Biopython dnac1=250, dnac2=0). primer3's calc_tm
    treats dna_conc as total strand concentration (strands equimolar, divided by 4). Both conventions are reported."""
    import primer3
    from Bio.SeqUtils import MeltingTemp as mt
    theirs = [primer3.calc_tm(s, mv_conc=50, dv_conc=0, dntp_conc=0, dna_conc=250) for s in oligos.values()]
    mine = [dna.calculate(s)["melting_temp"]["nearest_neighbor"] for s in oligos.values()]
    matched = [mt.Tm_NN(s, Na=50, dnac1=125, dnac2=125) for s in oligos.values()]

    def summ(a, b):
        d = [x - y for x, y in zip(a, b)]
        ma, mb = statistics.mean(a), statistics.mean(b)
        r = sum((x - ma) * (y - mb) for x, y in zip(a, b)) / ((sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5)
        return {"mean_difference_C": round(statistics.mean(d), 2), "max_abs_difference_C": round(max(abs(x) for x in d), 2), "pearson_r": round(r, 4)}

    return {"tool": "primer3-py calc_tm (SantaLucia 1998)", "what": "nearest-neighbour Tm of 18-30 nt oligos, 50 mM Na+, 250 nM",
            "n": len(oligos), "as_used_in_app (primer in excess)": summ(mine, theirs),
            "same_concentration_convention (equimolar strands, BioSeq Lab's table and salt formula)": summ(matched, theirs)}


def main():
    for t in ("compseq", "revseq", "transeq", "getorf", "fuzznuc", "newcpgreport"):
        need(t)
    rng = random.Random(SEED)
    ts = build_testset(rng)
    (OUT / "testset").mkdir(exist_ok=True)
    for name in ("general", "islands", "oligos"):
        write_fasta(OUT / "testset" / f"{name}.fa", ts[name])
    (OUT / "testset" / "islands_truth.json").write_text(json.dumps(ts["truth"]))
    tmp = Path(tempfile.mkdtemp())
    general, islands = ts["general"], ts["islands"]
    results = [
        cmp_counts(general, tmp), cmp_revcomp(general, tmp), cmp_translation(general, tmp),
        cmp_orfs(general, tmp), cmp_restriction(general, tmp), cmp_cpg({**islands, **{k: general[k] for k in list(general)[:10]}}, tmp, ts["truth"]),
        cmp_tm(ts["oligos"]),
    ]
    (OUT / "results.json").write_text(json.dumps(results, indent=2))
    print(f"Test set: {len(general)} random sequences (800-6000 bp, GC 35-70 %, enzyme sites planted), "
          f"{len(islands)} island sequences, {len(ts['oligos'])} oligos; seed {SEED}\n")
    for r in results:
        line = f"{r['tool']:42s} {r['what']}"
        if "agree" in r:
            line += f"\n    agree: {r['agree']}/{r['n']}"
        print(line)
        for k, v in r.items():
            if k not in ("tool", "what", "n", "agree", "mismatches", "examples"):
                print(f"    {k}: {v}")
        for m in r.get("mismatches", [])[:3]:
            print("    mismatch:", m)
        for m in r.get("examples", [])[:3]:
            print("    example:", m)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
