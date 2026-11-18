"""
Upload MetagenApp reference files to Zenodo.

Usage:
    python upload_zenodo.py                 # v1.1 reference files (default)
    python upload_zenodo.py --set v1.0      # legacy v1.0 model
    METAGENAPP_REFS=/path/to/upload python upload_zenodo.py --set bench-v1.1
                                            # benchmark outputs + mothur/QIIME 2 references
    METAGENAPP_REFS=/path/to/staging python upload_zenodo.py --set validation
                                            # independent validation evidence (see
                                            # scripts/stage_validation_release.sh)
    python upload_zenodo.py --resume DEP_ID # continue an existing draft

Files are read from $METAGENAPP_REFS (default: /data/databases/metagenapp_refs).
You will be prompted for your Zenodo API token (scope deposit:write).
The token is never saved to disk. The deposit is left as a draft: review it
on the Zenodo website and publish it there.
"""

import getpass
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
import urllib.error
from pathlib import Path

# ---------------------------------------------------------------------------
# Files to upload
# ---------------------------------------------------------------------------

REFS_ROOT = Path(os.getenv("METAGENAPP_REFS", "/data/databases/metagenapp_refs"))

SOFTWARE_DOI_V11 = "10.5281/zenodo.23325861"

SETS = {
    # v1.1: files used by `--mode ref --marker 16S --classifier wang`
    # (metagen_config.SILVA_REFMODE_* and WANG_MODEL_16S)
    "v1.1": {
        "files": [
            "16S_silva1382_full/wang_silva1382_full_species.npz",
            # gzip -n -9: the plain FASTA (590 MB) never got through a single PUT,
            # Zenodo kept answering 502 midway
            "16S_silva1382_full/silva1382_full_derep.fasta.gz",
            "16S_silva1382_full/silva1382_full_derep.tax",
        ],
        "metadata": {
            "title": "MetagenApp v1.1 — 16S reference files (SILVA 138.2 NR99, Wang classifier)",
            "upload_type": "dataset",
            "description": (
                "Reference files for MetagenApp v1.1 "
                f"(software: https://doi.org/{SOFTWARE_DOI_V11}), the version used in the "
                "MetagenApp benchmark manuscript (ECCB 2026 Research Topic, Frontiers). "
                "They are the files read by <code>--mode ref --marker 16S --classifier wang</code>."
                "<ul>"
                "<li><b>wang_silva1382_full_species.npz</b> — Wang naive Bayes classifier "
                "(k = 8, 100 bootstraps of 1/8 of the k-mers; sparse format) trained on "
                "SILVA 138.2 NR99 Bacteria/Archaea (451,555 sequences) with classes down to "
                "species; MetagenApp reports the lineage to genus at confidence 0.80.</li>"
                "<li><b>silva1382_full_derep.fasta.gz</b> / <b>silva1382_full_derep.tax</b> — "
                "full-length SILVA 138.2 NR99 Bacteria/Archaea, dereplicated "
                "(410,693 unique sequences, 5,128 genera; conflicting taxonomies resolved by "
                "≥90% consensus or LCA), used for reference mapping in ref mode.</li>"
                "</ul>"
                "<p>SHA-256 checksums:</p>{checksums}"
                "<p>Place the files in <code>$METAGENAPP_REFS/16S_silva1382_full/</code> "
                "(decompress the FASTA with <code>gunzip</code>), "
                "or run <code>python download_model.py</code> from the repository. "
                "Build scripts and usage: https://github.com/mijailcampos/metagenapp</p>"
                "<p>Derived from the SILVA SSU Ref NR99 138.2 database (CC BY 4.0). "
                "Please also cite: Quast C. et al. (2013) The SILVA ribosomal RNA gene "
                "database project: improved data processing and web-based tools. "
                "Nucleic Acids Research 41(D1):D590–D596. "
                "https://doi.org/10.1093/nar/gks1219</p>"
            ),
            "creators": [{"name": "Campos Compeán, José Mijail", "affiliation": ""}],
            "keywords": [
                "16S rRNA", "metabarcoding", "taxonomic classification", "SILVA",
                "naive Bayes classifier", "microbiome", "bioinformatics",
            ],
            "license": "cc-by-4.0",
            "version": "1.1",
            "related_identifiers": [
                {"identifier": SOFTWARE_DOI_V11, "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.1093/nar/gks1219", "relation": "isDerivedFrom", "scheme": "doi"},
            ],
        },
    },
    # bench-v1.1: outputs of the three pipelines in the v1.1 benchmark, plus the mothur and
    # QIIME 2 reference files. Run with METAGENAPP_REFS pointing at the staged upload folder.
    "bench-v1.1": {
        "files": [
            "README.md",
            "benchmark_outputs_v1.1.tar.gz",
            "silva-138.2-99-nb-classifier.qza",
            "silva_138_2_nr99_mothur.filtered.tax.gz",
            "silva.seed_v138_2.pcr.align.gz",
            "silva_subset.py",
        ],
        "metadata": {
            "title": "MetagenApp v1.1 benchmark — outputs of MetagenApp, mothur and QIIME 2, "
                     "and reference files",
            "upload_type": "dataset",
            "description": (
                "Final outputs of the three pipelines compared in the MetagenApp benchmark "
                "manuscript (ECCB 2026 Research Topic, Frontiers): MetagenApp v1.1 "
                f"(https://doi.org/{SOFTWARE_DOI_V11}), mothur v.1.48.5 and QIIME 2 2024.10.1, "
                "on 36 nasal/pharyngeal 16S rRNA V3–V4 libraries (SRA PRJNA1051577) and three "
                "mock communities (PRJNA667146, PRJNA659641)."
                "<ul>"
                "<li><b>benchmark_outputs_v1.1.tar.gz</b> — for each pipeline and dataset: "
                "feature tables, taxonomic assignments, representative sequences, run scripts "
                "and logs (QIIME 2 artifacts include their provenance); sample metadata and the "
                "expected composition of the mocks.</li>"
                "<li><b>silva-138.2-99-nb-classifier.qza</b> — QIIME 2 classifier "
                "(SILVA 138.2 NR99, full length, RESCRIPt).</li>"
                "<li><b>silva_138_2_nr99_mothur.filtered.tax.gz</b> — mothur classification "
                "taxonomy (lineages to species).</li>"
                "<li><b>silva.seed_v138_2.pcr.align.gz</b> — mothur alignment template.</li>"
                "<li><b>silva_subset.py</b> — rebuilds the mothur classification FASTA from the "
                "official SILVA 138.2 file (checksum-verified recipe in README.md).</li>"
                "</ul>"
                "<p>MetagenApp reference files: https://doi.org/10.5281/zenodo.23326733. "
                "Analysis scripts: https://github.com/mijailcampos/metagenapp. "
                "See README.md for the layout, units (OTUs vs ASVs), parameters and the "
                "correspondence with the manuscript tables.</p>"
                "<p>SHA-256 checksums:</p>{checksums}"
                "<p>Reference files are derived from SILVA 138.2 (CC BY 4.0). Please also cite: "
                "Quast C. et al. (2013) Nucleic Acids Research 41(D1):D590–D596. "
                "https://doi.org/10.1093/nar/gks1219</p>"
            ),
            "creators": [{"name": "Campos Compeán, José Mijail", "affiliation": ""}],
            "keywords": [
                "16S rRNA", "metabarcoding", "benchmark", "mock community", "mothur",
                "QIIME 2", "SILVA", "microbiome", "bioinformatics",
            ],
            "license": "cc-by-4.0",
            "version": "1.1",
            "related_identifiers": [
                {"identifier": SOFTWARE_DOI_V11, "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.23326733", "relation": "references", "scheme": "doi"},
                {"identifier": "10.1093/nar/gks1219", "relation": "isDerivedFrom", "scheme": "doi"},
            ],
        },
    },
    # validation: evidence archive of the independent mock-community validation
    # (validation_independent_mocks/, plan §7). Stage with
    # scripts/stage_validation_release.sh and run with METAGENAPP_REFS pointing there.
    "validation": {
        "files": [
            "README.md",
            "validation_independent_mocks.tar.gz",
        ],
        "metadata": {
            "title": "MetagenApp independent mock-community validation — pre-specified plan, "
                     "scripts, logs and outputs (MetagenApp v1.1 and v1.2.3, mothur, QIIME 2)",
            "upload_type": "dataset",
            "description": (
                "Evidence archive of the evaluation of MetagenApp, mothur v.1.48.5 and "
                "QIIME 2 2024.10.1 on ten ZymoBIOMICS mock-community libraries (16S rRNA "
                "V3–V4, 341F/805R) that were not used during the development of MetagenApp "
                "(BioProjects PRJNA1069904, PRJEB88026 and PRJNA781121), reported in the "
                "MetagenApp benchmark manuscript (ECCB 2026 Research Topic, Frontiers in "
                "Bioinformatics) as Results §9, Table 8 and Supplementary Tables 1–5."
                "<p>The analysis plan was committed to the public repository "
                "(commit e353b80, 11 November 2026, 19:51 UTC) before the reads were "
                "downloaded and before any pipeline was run. The pre-specified evaluation "
                "used the released MetagenApp v1.1 "
                f"(https://doi.org/{SOFTWARE_DOI_V11}); its primer-trimming step discarded "
                "reads in which the primers were preceded by spacer sequences, and this "
                "result is reported in full. Two post hoc reanalyses, run after these "
                "results were known and reported separately, are also included: (A) tag v1.1 "
                "with only the primer-trimming step replaced, and (B) the released "
                "MetagenApp v1.2.3 (https://doi.org/10.5281/zenodo.24170815), declared in "
                "Amendment 1 (commit 14c6a1c) before it was run. They are not an independent "
                "validation of the corrected implementation.</p>"
                "<ul>"
                "<li><b>validation_independent_mocks.tar.gz</b> — the plan, the amendment, "
                "download, run and evaluation scripts as executed, complete run logs, and "
                "final outputs (feature tables with taxonomy for each pipeline, metrics per "
                "set and per library, retention denominators, regression against Table 7, "
                "and the Salmonella check). Snapshot of "
                "<code>validation_independent_mocks/</code> at commit {commit}.</li>"
                "<li><b>README.md</b> — timeline, contents, deviations from the plan and "
                "what is not included.</li>"
                "</ul>"
                "<p>Raw reads are available from ENA/SRA (run accessions in "
                "<code>scripts/input_map.tsv</code>). Benchmark outputs of the manuscript: "
                "https://doi.org/10.5281/zenodo.23349702. MetagenApp reference files: "
                "https://doi.org/10.5281/zenodo.23326733. Repository: "
                "https://github.com/mijailcampos/metagenapp. "
                "Some file names and log messages are in Spanish.</p>"
                "<p>SHA-256 checksums:</p>{checksums}"
            ),
            "creators": [{"name": "Campos Compeán, José Mijail", "affiliation": ""}],
            "keywords": [
                "16S rRNA", "metabarcoding", "mock community", "validation",
                "pre-registration", "benchmark", "mothur", "QIIME 2", "ZymoBIOMICS",
                "microbiome", "bioinformatics",
            ],
            "license": "cc-by-4.0",
            "version": "1.0",
            # The DOI is reserved when the draft is created, so the manuscript and the
            # cover letter can cite it before the record is published
            "prereserve_doi": True,
            "related_identifiers": [
                {"identifier": SOFTWARE_DOI_V11, "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.24170815", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.23349702", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.23326733", "relation": "references", "scheme": "doi"},
                {"identifier": "https://github.com/mijailcampos/metagenapp/tree/{commit}/validation_independent_mocks",
                 "relation": "isIdenticalTo", "scheme": "url"},
            ],
        },
    },
    # v1.0: legacy naive-v2 model (published as 10.5281/zenodo.20076968)
    "v1.0": {
        "files": [
            "16S/models/naive_model_silva_v1.pkl",
            "16S/silva_reference.fasta",
        ],
        "metadata": {
            "title": "MetagenApp SILVA v1 — 16S classifier model and reference (v1.0)",
            "upload_type": "dataset",
            "description": (
                "Reference models for MetagenApp v1.0, a fast 16S/18S metabarcoding pipeline. "
                "Includes:<br>"
                "<ul>"
                "<li><b>naive_model_silva_v1.pkl</b> — naive-v2 classifier trained on SILVA 138 NR99 "
                "(83,000 taxa, Wang-style bootstrap k-mer confidence, threshold 0.60). "
                "Achieves 91.1% genus resolution on pharyngeal microbiome benchmarks.</li>"
                "<li><b>silva_reference.fasta</b> — SILVA 138 NR99 reference sequences used for "
                "EDLib pairwise alignment fallback (ref mode).</li>"
                "</ul>"
                "<p>SHA-256 checksums:</p>{checksums}"
                "See the MetagenApp repository for installation and usage instructions."
            ),
            "creators": [{"name": "Campos Compeán, José Mijail", "affiliation": ""}],
            "keywords": [
                "16S rRNA", "metagenomics", "metabarcoding", "taxonomic classification",
                "SILVA", "microbiome", "bioinformatics",
            ],
            "license": "cc-by-4.0",
            "version": "1.0",
            "related_identifiers": [
                {
                    "identifier": "https://github.com/mijailcampos/metagenapp",
                    "relation": "isSupplementTo",
                    "scheme": "url",
                }
            ],
        },
    },
}

ZENODO_API = "https://zenodo.org/api"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _request(method: str, url: str, token: str, data=None, headers=None) -> dict:
    req_headers = {"Authorization": f"Bearer {token}", "Content-Type": "application/json"}
    if headers:
        req_headers.update(headers)

    body = json.dumps(data).encode() if data is not None else None
    req = urllib.request.Request(url, data=body, headers=req_headers, method=method)

    try:
        with urllib.request.urlopen(req) as resp:
            raw = resp.read()
            return json.loads(raw) if raw else {}  # DELETE returns 204 with no body
    except urllib.error.HTTPError as e:
        body = e.read().decode()
        raise RuntimeError(f"HTTP {e.code} {e.reason}: {body}") from e


def _checksums(path: Path) -> tuple[str, str]:
    """Return (sha256, md5); Zenodo reports md5 for uploaded files."""
    sha, md5 = hashlib.sha256(), hashlib.md5()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            sha.update(chunk)
            md5.update(chunk)
    return sha.hexdigest(), md5.hexdigest()


def _upload_file(path: Path, files_url: str, token: str, attempts: int = 6):
    """Upload one file through the InvenioRDM draft files API (init, content, commit).

    The legacy bucket PUT (/api/files/<bucket>/<name>) returned 502 from Zenodo's
    nginx for the 1.2 GB model; the RDM API is the one the Zenodo web uploader uses.
    Zenodo still answers 502 now and then in the middle of a long PUT, and after
    that the entry stays locked ("already being uploaded"), so curl's own retries
    are useless: each attempt deletes the entry and starts it again.
    """
    key = path.name
    for attempt in range(1, attempts + 1):
        if attempt > 1:
            wait = 60 * (attempt - 1)
            print(f"  Attempt {attempt}/{attempts} in {wait} s...")
            time.sleep(wait)
            try:
                _request("DELETE", f"{files_url}/{key}", token)
            except RuntimeError as e:
                print(f"  (delete before retry: {e})")
        _request("POST", files_url, token, data=[{"key": key}])
        cmd = [
            "curl", "--progress-bar", "--fail-with-body",
            # IPv4 + HTTP/1.1: long uploads over IPv6 were reset by peer (curl exit 56)
            "-4", "--http1.1",
            "-X", "PUT",
            # Token read from stdin so it does not show up in `ps`
            "-H", "@-",
            "-H", "Content-Type: application/octet-stream",
            "--upload-file", str(path),
            f"{files_url}/{key}/content",
        ]
        result = subprocess.run(cmd, input=f"Authorization: Bearer {token}\n", text=True)
        print()
        if result.returncode == 0:
            _request("POST", f"{files_url}/{key}/commit", token)
            return
        print(f"  curl failed (exit {result.returncode})")
    raise RuntimeError(f"upload of {key} failed after {attempts} attempts")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--set", dest="file_set", choices=list(SETS), default="v1.1",
                        help="Which reference set to upload (default: v1.1)")
    parser.add_argument("--resume", metavar="DEP_ID", type=int,
                        help="Resume an existing draft deposition instead of creating a new one")
    args = parser.parse_args()

    file_set = SETS[args.file_set]
    files = [REFS_ROOT / f for f in file_set["files"]]

    print(f"MetagenApp — Zenodo uploader (set {args.file_set})")
    print("=" * 50)

    # Validate files exist
    for f in files:
        if not f.exists():
            print(f"ERROR: File not found: {f}")
            sys.exit(1)
        print(f"  {f.name}  ({f.stat().st_size / 1e9:.2f} GB)")

    # Checksums go into the description and into SHA256SUMS.txt
    print("\nComputing SHA-256 checksums...")
    sums, md5s = {}, {}
    for f in files:
        sums[f.name], md5s[f.name] = _checksums(f)
        print(f"  {sums[f.name]}  {f.name}")

    tmpdir = Path(tempfile.mkdtemp(prefix="metagenapp_zenodo_"))
    sums_file = tmpdir / "SHA256SUMS.txt"
    sums_file.write_text("".join(f"{h}  {name}\n" for name, h in sums.items()))
    upload_paths = files + [sums_file]

    metadata = json.loads(json.dumps(file_set["metadata"]))
    checksums_html = "<ul>" + "".join(
        f"<li><code>{name}</code>: <code>{h}</code></li>" for name, h in sums.items()
    ) + "</ul>"
    metadata["description"] = metadata["description"].replace("{checksums}", checksums_html)
    # Sets that cite a repository snapshot read its full hash from COMMIT.txt
    # (written by scripts/stage_validation_release.sh)
    if "{commit}" in json.dumps(metadata):
        commit_file = REFS_ROOT / "COMMIT.txt"
        if not commit_file.exists():
            print(f"ERROR: {commit_file} not found (needed for this set)")
            sys.exit(1)
        commit = commit_file.read_text().strip()
        metadata = json.loads(json.dumps(metadata).replace("{commit}", commit))

    print()
    token = getpass.getpass("Zenodo API token: ").strip()
    if not token:
        print("ERROR: Token required.")
        sys.exit(1)

    # 1. Create or resume deposition
    if args.resume:
        print(f"\n[1/4] Resuming deposition {args.resume}...")
        # A pending file left by an interrupted upload makes the legacy deposition
        # endpoint answer 500, so drop unfinished entries before calling it
        resume_files = f"{ZENODO_API}/records/{args.resume}/draft/files"
        for f in _request("GET", resume_files, token).get("entries", []):
            if f.get("status") != "completed":
                print(f"  Removing unfinished upload: {f['key']}")
                _request("DELETE", f"{resume_files}/{f['key']}", token)
        dep = _request("GET", f"{ZENODO_API}/deposit/depositions/{args.resume}", token)
    else:
        print("\n[1/4] Creating Zenodo deposition...")
        dep = _request("POST", f"{ZENODO_API}/deposit/depositions", token, data={})

    dep_id = dep["id"]
    deposit_url = dep["links"]["html"]
    print(f"  Deposition ID: {dep_id}")
    print(f"  Draft URL: {deposit_url}")

    # 2. Upload files
    # Files already complete in the draft (same size and md5) are skipped, so --resume
    # only re-sends what is missing or broken
    files_url = f"{ZENODO_API}/records/{dep_id}/draft/files"
    existing = {
        f["key"]: f
        for f in _request("GET", files_url, token).get("entries", [])
    }
    md5s[sums_file.name] = _checksums(sums_file)[1]

    print("\n[2/4] Uploading files...")
    for path in upload_paths:
        print(f"\n  {path.name}  ({path.stat().st_size/1e9:.2f} GB)")
        done = existing.get(path.name)
        if (done and done.get("status") == "completed"
                and done.get("size") == path.stat().st_size
                and (done.get("checksum") or "").removeprefix("md5:") == md5s[path.name]):
            print(f"  Already in the draft (size and md5 match), skipping")
            continue
        if done:
            # Pending or mismatched entry from an interrupted run: remove it first
            _request("DELETE", f"{files_url}/{path.name}", token)
        _upload_file(path, files_url, token)
        print(f"  Done: {path.name}")

    # 3. Add metadata
    print("\n[3/4] Setting metadata...")
    _request("PUT", f"{ZENODO_API}/deposit/depositions/{dep_id}", token, data={"metadata": metadata})
    print("  Metadata saved.")
    reserved = (_request("GET", f"{ZENODO_API}/deposit/depositions/{dep_id}", token)
                .get("metadata", {}).get("prereserve_doi", {}).get("doi"))
    if reserved:
        print(f"  Reserved DOI (active once published): {reserved}")

    # 4. Done — DO NOT auto-publish, let the user review first
    print("\n[4/4] Upload complete.")
    print()
    print("=" * 50)
    print("NEXT STEPS:")
    print(f"  1. Review your deposit at: {deposit_url}")
    print(f"  2. Check title, description, and files look correct")
    print(f"  3. Click 'Publish' on the Zenodo web page")
    print(f"  4. Copy the DOI and update download_model.py")
    print("=" * 50)
    print()
    print("Deposit ID (save this):", dep_id)


if __name__ == "__main__":
    main()
