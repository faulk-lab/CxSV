#!/usr/bin/env python
"""Download contig-to-CHM13v2 alignments of the adjudication individuals.

Both consortia publish indexed BAMs of every haplotype assembly aligned to
T2T-CHM13v2 (= hs1):
  HGSVC3  Verkko v1.4.1 hap1/hap2, minimap2 v2.26 (IGSR FTP working/
          2023*_verkko_batch*/alignments/contig_to_ref/t2tv2/), md5 in the
          batch MANIFEST
  HPRC r2 hifiasm hap1/hap2 (or pat/mat), winnowmap (s3 human-pangenomics,
          index annotation/alignments_to_ref/..._chm13_winnowmap_...csv);
          no upstream checksum -> md5/sha256 recorded at download
Inputs:  <sample_dir>/sample_calls.tsv (individual_id, asm_source)
Also the haplotype assemblies themselves (bgzipped FASTA + .fai + .gzi; HGSVC3
md5 from the batch MANIFEST, HPRC md5 from the .md5 sidecar), used for local
realignment of contig segments the published alignment left unaligned.
Outputs: <assemblies_dir>/<source>/<individual>/<file> (+ .bai)
         <assemblies_dir>/MANIFEST.spectrum.tsv  source, individual, haplotype,
             file, url, bytes, md5_expected, md5, sha256, status
         <sample_dir>/alignment_files.tsv  per individual x haplotype: local bam, fasta
Checks free space on the target filesystem and refuses to exceed
adjudication.max_total_gb. Existing complete files (md5 match or size match
when no upstream md5) are not re-downloaded. Nothing else is deleted.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import io
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from analysis.population.lib import popcfg  # noqa: E402
from analysis.population.lib import spectrum as sp  # noqa: E402


def fetch_text(url: str) -> str:
    with urllib.request.urlopen(url, timeout=60) as r:
        return r.read().decode()


def s3_to_https(uri: str, base: str) -> str:
    return base.rstrip("/") + "/" + uri.removeprefix("s3://")


def hgsvc3_files(src: dict, individuals: set[str]) -> list[dict]:
    rows = []
    for man in src["hgsvc3_manifests"]:
        txt = fetch_text(f"{src['hgsvc3_ftp']}/{man}")
        for line in txt.splitlines():
            f = line.split("\t")
            if len(f) >= 3 and "/assemblies/" in f[0]:
                name, ind = f[0].rsplit("/", 1)[1], f[0].split("/")[-2]
                for hap in ("hap1", "hap2"):
                    if ind in individuals and any(name.endswith(f"asm-{hap}.fasta.gz{x}") for x in ("", ".fai", ".gzi")):
                        rows.append({"source": "HGSVC3", "individual_id": ind, "haplotype": hap, "file": name,
                                     "url": f"{src['hgsvc3_ftp']}/{f[0]}", "bytes_expected": int(f[1]),
                                     "md5_expected": f[2]})
                continue
            if len(f) < 3 or "/contig_to_ref/t2tv2/" not in f[0]:
                continue
            name = f[0].rsplit("/", 1)[1]
            ind = f[0].split("/")[-2]
            for hap in ("hap1", "hap2"):
                if ind in individuals and (name.endswith(f"asm-{hap}.t2tv2.sort.bam")
                                           or name.endswith(f"asm-{hap}.t2tv2.sort.bam.bai")):
                    rows.append({"source": "HGSVC3", "individual_id": ind, "haplotype": hap, "file": name,
                                 "url": f"{src['hgsvc3_ftp']}/{f[0]}", "bytes_expected": int(f[1]),
                                 "md5_expected": f[2]})
    return rows


def hprc_files(src: dict, individuals: set[str]) -> list[dict]:
    rows = []
    t = pd.read_csv(io.StringIO(fetch_text(f"{src['hprc_tables']}/{src['hprc_assembly_index']}")))
    for r in t[t["sample_id"].isin(individuals)].itertuples():
        md5 = None
        try:
            md5 = fetch_text(s3_to_https(r.assembly_md5, src["s3_https"])).split()[0]
        except Exception:     # md5 sidecar missing: record our own digest only
            pass
        for uri, exp in ((r.assembly, md5), (r.assembly_fai, None), (r.assembly_gzi, None)):
            rows.append({"source": "HPRC_r2", "individual_id": r.sample_id, "haplotype": f"hap{r.haplotype}",
                         "file": uri.rsplit("/", 1)[1], "url": s3_to_https(uri, src["s3_https"]),
                         "bytes_expected": None, "md5_expected": exp})
    for key in ("hprc_bam_index", "hprc_bai_index"):
        t = pd.read_csv(io.StringIO(fetch_text(f"{src['hprc_tables']}/{src[key]}")))
        loc = "location" if "location" in t.columns else t.columns[-1]
        for r in t[t["sample_id"].isin(individuals)].itertuples():
            uri = getattr(r, loc)
            rows.append({"source": "HPRC_r2", "individual_id": r.sample_id, "haplotype": f"hap{r.haplotype}",
                         "file": uri.rsplit("/", 1)[1], "url": s3_to_https(uri, src["s3_https"]),
                         "bytes_expected": None, "md5_expected": None})
    return rows


def digest(path: Path):
    m, s = hashlib.md5(), hashlib.sha256()
    with open(path, "rb") as fh:
        for ch in iter(lambda: fh.read(1 << 22), b""):
            m.update(ch); s.update(ch)
    return m.hexdigest(), s.hexdigest()


def download(row: dict, root: Path) -> dict:
    dest = root / row["source"] / row["individual_id"] / row["file"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    status = "present"
    if not dest.exists():
        cmd = ["curl", "-sS", "-L", "--fail", "--retry", "5", "--retry-delay", "10", "-C", "-", "-o", str(tmp), row["url"]]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            return {**row, "local": str(dest), "bytes": None, "md5": None, "sha256": None,
                    "status": f"curl_error:{p.returncode}:{p.stderr.strip()[:200]}"}
        tmp.rename(dest)
        status = "downloaded"
    md5, sha = digest(dest)
    nbytes = dest.stat().st_size
    if row["md5_expected"] and md5 != row["md5_expected"]:
        status = "md5_mismatch"
    elif row["bytes_expected"] and nbytes != row["bytes_expected"]:
        status = "size_mismatch"
    return {**row, "local": str(dest), "bytes": nbytes, "md5": md5, "sha256": sha, "status": status}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--spectrum-config", required=True)
    ap.add_argument("--sample-dir", required=True)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    cfg = popcfg.load_config(a.config)
    popcfg.check_release_pin(cfg)
    acfg = sp.load_track_config(a.spectrum_config)["adjudication"]
    root = Path(acfg["assemblies_dir"]); root.mkdir(parents=True, exist_ok=True)
    samp = pd.read_csv(Path(a.sample_dir) / "sample_calls.tsv", sep="\t")
    need = samp.groupby("asm_source")["individual_id"].apply(set).to_dict()
    rows = hgsvc3_files(acfg["sources"], need.get("HGSVC3", set())) + hprc_files(acfg["sources"], need.get("HPRC_r2", set()))
    est = sum(r["bytes_expected"] or 1.2e9 for r in rows if r["file"].endswith((".bam", ".fa.gz", ".fasta.gz")))
    free = shutil.disk_usage(root).free
    print(f"files {len(rows)}; estimated {est/1e9:.1f} GB; free {free/1e12:.2f} TB", flush=True)
    if est > acfg["max_total_gb"] * 1e9 or est > 0.5 * free:
        raise SystemExit("refusing: estimated download exceeds the cap or half of the free space")
    with cf.ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda r: download(r, root), rows))
    man = pd.DataFrame(res)
    mpath = root / "MANIFEST.spectrum.tsv"
    man.drop(columns=["local"]).to_csv(mpath, sep="\t", index=False)
    bams = man[man["file"].str.endswith(".bam")][["source", "individual_id", "haplotype", "local", "status"]]
    fa = man[man["file"].str.endswith((".fa.gz", ".fasta.gz"))][["individual_id", "haplotype", "local", "status"]]
    bams = bams.rename(columns={"local": "bam"}).merge(
        fa.rename(columns={"local": "fasta", "status": "fasta_status"}), on=["individual_id", "haplotype"], how="left")
    bams.to_csv(Path(a.sample_dir) / "alignment_files.tsv", sep="\t", index=False)
    print(man["status"].value_counts().to_string())
    print("found individuals:", bams["individual_id"].nunique(), "of", samp["individual_id"].nunique())
    print("total GB:", round(man["bytes"].fillna(0).sum() / 1e9, 1))


if __name__ == "__main__":
    main()
