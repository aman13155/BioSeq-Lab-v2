"""
Sequence analysis pipeline, refactored from computational_biology_lessons.ipynb.

Same steps as the notebook (QC -> BLAST -> annotation -> ORFs -> recommendation),
but every function returns plain dicts so FastAPI can serialise them.
"""
from __future__ import annotations

import io
import os
import re
import time
import threading
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import math
from collections import Counter
from datetime import datetime, timezone
from typing import Any, Callable, Dict, List, Optional

from Bio import Entrez, SeqIO
from Bio.Blast import NCBIWWW, NCBIXML
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction, molecular_weight

# NCBI requires a contact email for Entrez. Set NCBI_EMAIL in Render's env vars.
Entrez.email = os.getenv("NCBI_EMAIL", "")
Entrez.tool = "bioseq-lab"

DNA_CHARS = set("ATGC")
RNA_CHARS = set("AUGC")
PROTEIN_CHARS = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_NUC = set("NRYSWKMBDHV")
AMBIGUOUS_PROTEIN = set("XBZJ")

MAX_QC_LENGTH = 50_000
MAX_BLAST_LENGTH = 5_000


# --------------------------------------------------------------------------
# Input cleaning
# --------------------------------------------------------------------------
def clean_sequence(raw: str) -> str:
    """Single raw or FASTA record; only whitespace/ASCII digits are formatting."""
    lines = [ln.strip() for ln in raw.splitlines() if ln.strip()]
    headers = [i for i, ln in enumerate(lines) if ln.startswith(">")]
    if len(headers) > 1:
        raise ValueError("Multiple FASTA records are not supported; submit one record per request.")
    if headers and headers[0] != 0:
        raise ValueError("FASTA header must precede sequence content.")
    body = "".join(lines[1:] if headers else lines)
    cleaned = re.sub(r"[\s0-9]", "", body)
    if re.search(r"[^A-Za-z]", cleaned):
        raise ValueError("Unsupported sequence symbol; use letters, whitespace or numeric position labels.")
    return cleaned.upper()


# --------------------------------------------------------------------------
# Quality control
# --------------------------------------------------------------------------
def detect_sequence_type(sequence: str) -> str:
    """DNA / RNA / Protein / Unknown.

    The notebook version classed any DNA containing N (or R, Y, K, ...) as
    Protein, because those letters are also amino acids. Here a sequence is
    nucleotide if >= 90% of it is A/C/G/T/U/N and every letter is IUPAC.
    """
    if not sequence:
        return "Unknown"
    seq_set = set(sequence)
    nuc_like = sum(1 for c in sequence if c in "ACGTUN") / len(sequence)
    if "T" in seq_set and "U" in seq_set:
        return "Unknown"
    if nuc_like >= 0.9 and seq_set <= (set("ACGTU") | AMBIGUOUS_NUC):
        return "RNA" if ("U" in seq_set and "T" not in seq_set) else "DNA"
    if seq_set <= (PROTEIN_CHARS | AMBIGUOUS_PROTEIN):
        return "Protein"
    return "Unknown"


def validate_sequence(sequence: str, seq_type: Optional[str] = None) -> Dict[str, Any]:
    issues: List[str] = []
    detected = detect_sequence_type(sequence)
    if seq_type is None:
        seq_type = detected
    elif seq_type != detected:
        issues.append(f"Type mismatch: specified {seq_type} but detected {detected}")

    length = len(sequence)
    if length < 10:
        issues.append(f"Sequence very short ({length} bp/aa)")
    if length > 50_000:
        issues.append(f"Sequence very long ({length} bp/aa) - may take time to process")

    seq_set = set(sequence)
    ambiguous_count = 0
    if seq_type == "DNA":
        valid = DNA_CHARS | AMBIGUOUS_NUC
        ambiguous_count = sum(1 for c in sequence if c in AMBIGUOUS_NUC)
    elif seq_type == "RNA":
        valid = RNA_CHARS | AMBIGUOUS_NUC
        ambiguous_count = sum(1 for c in sequence if c in AMBIGUOUS_NUC)
    elif seq_type == "Protein":
        valid = PROTEIN_CHARS | AMBIGUOUS_PROTEIN
        ambiguous_count = sum(1 for c in sequence if c in AMBIGUOUS_PROTEIN)
    else:
        issues.append(f"Unknown sequence type: {detected}")
        valid = set()

    invalid = seq_set - valid
    if invalid:
        issues.append(f"Invalid characters found: {sorted(invalid)}")

    if ambiguous_count and length:
        pct = ambiguous_count / length * 100
        if pct > 10:
            issues.append(f"High ambiguous content: {pct:.1f}%")

    gc_content = None
    if seq_type in ("DNA", "RNA") and not invalid:
        unambiguous = sum(sequence.count(c) for c in ("ACGT" if seq_type == "DNA" else "ACGU"))
        if unambiguous:
            gc_content = 100 * (sequence.count("G") + sequence.count("C")) / unambiguous
            if gc_content < 20 or gc_content > 80:
                issues.append(f"Unusual GC content: {gc_content:.1f}%")
        else:
            issues.append("GC content unavailable (no unambiguous residues).")
    mol_weight = None
    bio_type = {"DNA": "DNA", "RNA": "RNA", "Protein": "protein"}.get(seq_type)
    if bio_type and not invalid:
        if ambiguous_count:
            issues.append("Molecular weight unavailable (ambiguous residues).")
        else:
            try:
                mol_weight = float(molecular_weight(sequence, seq_type=bio_type))
            except ValueError:
                issues.append("Could not calculate molecular weight.")

    if seq_type in ("DNA", "RNA"):
        for base in "ATGCU":
            if base * 10 in sequence:
                issues.append(f"Long homopolymer repeat of {base} detected")
                break

    return {
        "is_valid": not invalid and length >= 10,
        "seq_type": seq_type,
        "length": length,
        "gc_content": gc_content,
        "molecular_weight": mol_weight,
        "ambiguous_count": ambiguous_count,
        "issues": issues,
        "composition": dict(sorted(Counter(sequence).items())),
    }


# --------------------------------------------------------------------------
# ORF finder (6 frames)
# --------------------------------------------------------------------------
def find_orfs(sequence: str, min_length: int = 100, limit: int = 30) -> Dict[str, Any]:
    seq = Seq(sequence.upper().replace("U", "T"))
    L = len(seq)
    stops = {"TAA", "TAG", "TGA"}
    orfs: List[Dict[str, Any]] = []

    for strand, nuc in ((1, seq), (-1, seq.reverse_complement())):
        s = str(nuc)
        for frame in range(3):
            i = frame
            while i < len(s) - 2:
                if s[i : i + 3] != "ATG":
                    i += 3
                    continue
                j = i + 3
                while j < len(s) - 2 and s[j : j + 3] not in stops:
                    j += 3
                if j >= len(s) - 2:  # no stop codon: incomplete ORF
                    break
                length = j - i + 3
                if length >= min_length:
                    protein = str(nuc[i : j + 3].translate(to_stop=True))
                    orfs.append(
                        {
                            "start": i + 1 if strand == 1 else L - j - 2,
                            "end": j + 3 if strand == 1 else L - i,
                            "strand": strand,
                            "frame": frame + 1,
                            "length": length,
                            "protein_length": len(protein),
                            "protein": protein[:1500],
                            "protein_truncated": len(protein) > 1500,
                        }
                    )
                i = j + 3  # skip nested ATGs inside this ORF

    orfs.sort(key=lambda o: o["length"], reverse=True)
    return {"count": len(orfs), "orfs": orfs[:limit]}


# --------------------------------------------------------------------------
# Quick analysis (instant, no network)
# --------------------------------------------------------------------------
def quick_analysis(raw: str, seq_type: Optional[str] = None, min_orf: int = 100) -> Dict[str, Any]:
    seq = clean_sequence(raw)
    qc = validate_sequence(seq, seq_type)
    result: Dict[str, Any] = {"sequence_length": len(seq), "qc": qc, "orfs": [], "orf_count": 0}
    if qc["is_valid"] and qc["seq_type"] in ("DNA", "RNA"):
        found = find_orfs(seq, min_length=max(30, min_orf))
        result["orfs"], result["orf_count"] = found["orfs"], found["count"]
    result["recommendation"] = (
        "Fix QC issues and re-submit"
        if not qc["is_valid"]
        else "QC passed. Run the database search to inspect similarity in the selected database."
    )
    return result


# --------------------------------------------------------------------------
# NCBI BLAST + annotation (slow: runs in a background job)
# --------------------------------------------------------------------------
BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
UA = "bioseq-lab/2.2 (educational project)"
# One limiter shared by all BLAST jobs in the single deployed application process.
BLAST_CONTACT_INTERVAL = 10.0
BLAST_RID_INTERVAL = 60.0
_BLAST_CONTACT_LOCK = threading.Lock()
_BLAST_LAST_CONTACT = None

def _wait_blast_contact() -> None:
    global _BLAST_LAST_CONTACT
    with _BLAST_CONTACT_LOCK:
        if _BLAST_LAST_CONTACT is not None:
            delay = BLAST_CONTACT_INTERVAL - (time.monotonic() - _BLAST_LAST_CONTACT)
            if delay > 0:
                time.sleep(delay)
        _BLAST_LAST_CONTACT = time.monotonic()



def _blast_request(params: Dict[str, Any], post: bool = False, timeout: int = 60) -> str:
    data = urllib.parse.urlencode(params)
    if post:
        req = urllib.request.Request(BLAST_URL, data=data.encode(), headers={"User-Agent": UA})
    else:
        req = urllib.request.Request(f"{BLAST_URL}?{data}", headers={"User-Agent": UA})
    _wait_blast_contact()
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", "replace")


def parse_blast_xml(xml: str, query_length: int, max_hits: int = 10, *, expected_program: Optional[str] = None, expected_database: Optional[str] = None) -> List[Dict[str, Any]]:
    """Parse a single-query NCBI BLAST XML result using the first HSP per hit."""
    # SearchInfo READY/no is not sufficient: NCBI can put errors in terminal XML.
    root = ET.fromstring(xml)
    iterations = root.findall("./BlastOutput_iterations/Iteration")
    if root.tag != "BlastOutput" or len(iterations) != 1:
        raise ValueError("Expected one classic BLAST XML query result.")
    iteration = iterations[0]
    if expected_program is not None and (root.findtext("BlastOutput_program") or "").strip().lower() != expected_program.lower():
        raise ValueError("BLAST XML program does not match the submitted program.")
    if expected_database is not None and (root.findtext("BlastOutput_db") or "").strip().lower() != expected_database.lower():
        raise ValueError("BLAST XML database does not match the submitted database.")
    outer_id = (root.findtext("BlastOutput_query-ID") or "").strip()
    inner_id = (iteration.findtext("Iteration_query-ID") or "").strip()
    if outer_id and inner_id and outer_id != inner_id:
        raise ValueError("BLAST XML query identifiers disagree.")
    if any(int(value or "0") != query_length for value in
           (root.findtext("BlastOutput_query-len"), iteration.findtext("Iteration_query-len"))):
        raise ValueError("BLAST XML query length does not match the submitted query.")
    message = (iteration.findtext("Iteration_message") or "").strip()
    if message and message.rstrip(".").lower() != "no hits found":
        raise RuntimeError(f"NCBI terminal XML message: {message}")
    hit_container = iteration.find("Iteration_hits")
    if hit_container is None:
        raise ValueError("BLAST XML is missing the hit container.")
    if message and len(hit_container):
        raise ValueError("BLAST XML contains contradictory no-hit message and hits.")
    record = NCBIXML.read(io.StringIO(xml))
    if query_length <= 0 or record.query_length != query_length:
        raise ValueError("BLAST XML query length does not match the submitted query.")
    hits = []
    for aln in record.alignments[:max_hits]:
        if not aln.hsps:
            raise ValueError("BLAST hit has no HSP.")
        hsp = aln.hsps[0]
        if not hsp.align_length or hsp.align_length < 0:
            raise ValueError("BLAST HSP has zero alignment length or a negative length.")
        if not (1 <= hsp.query_start <= query_length and 1 <= hsp.query_end <= query_length
                and 0 <= hsp.identities <= hsp.align_length):
            raise ValueError("BLAST HSP coordinates or identity are invalid.")
        if abs(hsp.query_end - hsp.query_start) + 1 > hsp.align_length:
            raise ValueError("BLAST HSP query span exceeds alignment length.")
        if not (math.isfinite(hsp.expect) and hsp.expect >= 0 and math.isfinite(hsp.bits) and hsp.bits >= 0):
            raise ValueError("BLAST HSP significance statistics are invalid.")
        species = "Unknown"
        if "[" in aln.title and "]" in aln.title:
            species = aln.title.split("[")[1].split("]")[0]
        hits.append({
            "accession": aln.accession,
            "definition": aln.title[:200],
            "e_value": hsp.expect,
            "bit_score": hsp.bits,
            "identity": hsp.identities / hsp.align_length * 100,
            "alignment_length": hsp.align_length,
            "query_coverage": 100 * (abs(hsp.query_end - hsp.query_start) + 1) / query_length,
            "species": species,
        })
    return hits


class BlastSubmissionRejected(RuntimeError):
    """NCBI returned no RID at submission."""


def blast_search(
    sequence: str,
    seq_type: str,
    max_hits: int = 10,
    e_value: float = 0.001,
    progress: Optional[Callable[..., None]] = None,
    max_wait: int = 900,
    fast: bool = True,
) -> List[Dict[str, Any]]:
    """NCBI BLAST through the URL API, reporting progress (stage, RID) as it goes.

    Split into submit / poll / fetch so the web page can show what is happening.
    Very short queries first try relaxed "short sequence" settings; if NCBI rejects
    those, the search is retried automatically with the standard settings.
    """
    note = progress or (lambda **kw: None)
    if seq_type == "Protein":
        program, database = "blastp", ("swissprot" if fast else "nr")
    elif seq_type in ("DNA", "RNA"):
        program, database = "blastn", ("refseq_rna" if fast else "nt")
    else:
        raise ValueError(f"Unknown sequence type: {seq_type}")

    base: Dict[str, Any] = {
        "CMD": "Put", "PROGRAM": program, "DATABASE": database, "QUERY": sequence,
        "HITLIST_SIZE": max_hits, "EXPECT": e_value, "FORMAT_TYPE": "XML",
        "tool": "bioseq-lab", "email": os.getenv("NCBI_EMAIL", ""),
    }
    if program == "blastn":
        base["MEGABLAST"] = "on"
    relaxed: Dict[str, Any] = {}
    if program == "blastp" and len(sequence) < 30:
        relaxed = {"WORD_SIZE": 2, "MATRIX_NAME": "PAM30", "EXPECT": 20000, "FILTER": "F", "COMPOSITION_BASED_STATISTICS": 0}
    if program == "blastn" and len(sequence) < 50:
        relaxed = {"MEGABLAST": "off", "WORD_SIZE": 7, "EXPECT": 1000, "FILTER": "F"}

    def attempt(params: Dict[str, Any]) -> List[Dict[str, Any]]:
        note(stage=f"Submitting to NCBI ({program} vs {database})...")
        text = _blast_request(params, post=True)
        rid_m = re.search(r"RID\s*=\s*(\S+)", text)
        eta_m = re.search(r"RTOE\s*=\s*(\d+)", text)
        if not rid_m:
            msg = re.search(r"Message ID#\d+\s*Error:\s*([^<\n]+)", text)
            raise BlastSubmissionRejected("NCBI rejected the search: " + (msg.group(1).strip() if msg else "no request ID came back."))
        rid = rid_m.group(1)
        eta = int(eta_m.group(1)) if eta_m else 30
        note(stage=f"Submitted. NCBI estimates about {eta}s.", rid=rid, eta=eta)

        start = time.monotonic()
        unknown = 0
        initial_wait = max(BLAST_RID_INTERVAL, eta)
        if initial_wait >= max_wait:
            raise TimeoutError(
                f"NCBI estimates {eta}s, beyond this service's {max_wait}s wait limit (RID {rid}). "
                "Retrieve the result by RID on the NCBI BLAST website when ready."
            )
        time.sleep(initial_wait)  # respect the upstream estimate and per-RID interval
        while True:
            waited = int(time.monotonic() - start)
            if time.monotonic() - start >= max_wait:
                raise TimeoutError(f"NCBI is still working after {max_wait // 60} minutes (RID {rid}). Retrieve the result by RID on NCBI BLAST when ready.")
            info = _blast_request({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid})
            if "Status=FAILED" in info:
                raise RuntimeError(f"NCBI reported that the search failed (RID {rid}).")
            if "Status=UNKNOWN" in info:
                unknown += 1  # can be a brief hiccup right after submitting; give it a few polls
                if unknown >= 3:
                    raise RuntimeError(f"NCBI does not recognise this search (RID {rid}).")
            elif "Status=READY" in info:
                markers = set(re.findall(r"(?im)^\s*ThereAreHits\s*=\s*(yes|no)\s*$", info))
                markers = {m.lower() for m in markers}
                if len(markers) > 1:
                    raise RuntimeError(f"NCBI SearchInfo contains contradictory hit indicators (RID {rid}).")
                reported_hits = next(iter(markers), None)
                break
            else:
                unknown = 0
            note(stage=f"NCBI is searching... {waited}s elapsed", rid=rid, eta=eta)
            remaining = max_wait - (time.monotonic() - start)
            if remaining <= 0:
                raise TimeoutError(f"NCBI is still working (RID {rid}); the service wait limit was reached.")
            time.sleep(min(BLAST_RID_INTERVAL, remaining))

        note(stage="Downloading results...", rid=rid)
        xml = _blast_request({"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid}, timeout=120)
        try:
            hits = parse_blast_xml(xml, len(sequence), max_hits, expected_program=program, expected_database=database)
            if (reported_hits == "no" and hits) or (reported_hits == "yes" and not hits):
                raise ValueError("SearchInfo and terminal XML disagree about hits.")
            return hits
        except Exception as exc:
            raise RuntimeError(f"NCBI result could not be verified (RID {rid}): {exc}") from exc

    if relaxed:
        try:
            return attempt({**base, **relaxed})
        except BlastSubmissionRejected:
            note(stage="NCBI did not accept the short-sequence settings. Retrying with standard settings...")
            return attempt(base)
    return attempt(base)


def fetch_annotation(accession: str, seq_type: str) -> Optional[Dict[str, Any]]:
    try:
        db = "protein" if seq_type == "Protein" else "nucleotide"
        handle = Entrez.efetch(db=db, id=accession, rettype="gb", retmode="text")
        record = SeqIO.read(handle, "genbank")
        handle.close()

        features = []
        for f in record.features[:10]:
            q = {k: (v[0] if len(v) == 1 else v) for k, v in f.qualifiers.items()}
            features.append({"type": f.type, "location": str(f.location), "qualifiers": q})

        refs = [
            {"title": r.title, "authors": r.authors, "journal": r.journal}
            for r in record.annotations.get("references", [])[:3]
        ]
        return {
            "accession": record.id,
            "description": record.description,
            "organism": record.annotations.get("organism", "Unknown"),
            "sequence_length": len(record.seq),
            "features": features,
            "references": refs,
        }
    except Exception:
        return None


def database_search(
    sequence: str, seq_type: str, fast: bool = True, progress: Optional[Callable[..., None]] = None
) -> Dict[str, Any]:
    """Describe search evidence, never infer novelty from an absent hit."""
    hits = blast_search(sequence, seq_type, max_hits=10, progress=progress, fast=fast)
    database = ("swissprot" if fast else "nr") if seq_type == "Protein" else ("refseq_rna" if fast else "nt")
    annotation = None
    thresholds = {"identity_pct": 99.0, "query_coverage_pct": 95.0, "max_e_value": 0.001}
    if not hits:
        status = "no_hits_in_selected_database"
        rec = "No hits were returned for the selected search settings; this does not establish biological novelty."
    else:
        best = hits[0]
        strong = (best["identity"] >= thresholds["identity_pct"]
                  and best.get("query_coverage", 0) >= thresholds["query_coverage_pct"]
                  and best["e_value"] <= thresholds["max_e_value"])
        status = "high_coverage_similarity" if strong else "partial_or_lower_confidence_similarity"
        rec = ("The top hit meets the descriptive similarity thresholds." if strong else
               "The top hit does not meet all descriptive similarity thresholds.") + " Review alignment, database scope and annotation; similarity alone is not identity or biological novelty."
        if progress:
            progress(stage="Reading annotation...")
        annotation = fetch_annotation(best["accession"], seq_type)
        # Correct the top-hit heuristic only with matching authoritative metadata.
        if annotation and annotation.get("accession", "").split(".")[0] == best["accession"].split(".")[0]:
            organism = annotation.get("organism")
            if organism and organism != "Unknown":
                best["species"] = organism
    return {"match_status": status, "blast_hits": hits, "best_annotation": annotation,
            "recommendation": rec, "database": database, "query_length": len(sequence),
            "retrieved_utc": datetime.now(timezone.utc).isoformat(), "thresholds": thresholds,
            "coverage_definition": "Top single HSP query span / query length; not union of HSPs."}
