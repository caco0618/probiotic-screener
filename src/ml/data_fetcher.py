"""
data_fetcher.py — Automated download of LAB genomes from NCBI and PROBIO.
"""
import os
import time
import json
import logging
import argparse
import requests
import pandas as pd
from pathlib import Path
from typing import Optional
from urllib.parse import urlencode

logger = logging.getLogger(__name__)

NCBI_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
NCBI_EMAIL = "lab_screening@example.com"

LAB_GENERA = [
    "Lactiplantibacillus",
    "Lacticaseibacillus",
    "Lactobacillus",
    "Limosilactobacillus",
    "Ligilactobacillus",
    "Lactococcus",
    "Streptococcus thermophilus",
    "Bifidobacterium",
    "Pediococcus",
    "Leuconostoc",
]

KNOWN_PROBIOTICS = {
    "Lactiplantibacillus plantarum WCFS1": ["gi_survival", "adhesion", "antagonism"],
    "Lacticaseibacillus rhamnosus GG": ["gi_survival", "adhesion", "immunomodulation"],
    "Lacticaseibacillus casei Shirota": ["gi_survival", "immunomodulation"],
    "Lactobacillus acidophilus NCFM": ["gi_survival", "adhesion"],
    "Bifidobacterium longum NCC2705": ["gi_survival", "immunomodulation"],
    "Lactococcus lactis MG1363": ["antagonism", "safety"],
    "Limosilactobacillus reuteri DSM 20016": ["gi_survival", "adhesion", "antagonism"],
    "Ligilactobacillus salivarius UCC118": ["antagonism", "adhesion"],
}


class NCBIFetcher:
    """Download LAB genomes from NCBI RefSeq using Entrez API."""

    def __init__(self, email: str = NCBI_EMAIL, api_key: Optional[str] = None):
        self.email = email
        self.api_key = api_key
        self.base_params = {"email": email, "tool": "probiotic_lab_pipeline"}
        if api_key:
            self.base_params["api_key"] = api_key

    def search_genomes(self, taxon: str, max_results: int = 100) -> list:
        """Search NCBI Assembly for genome accessions of a given taxon."""
        query = f'"{taxon}"[Organism] AND "complete genome"[Assembly Level] AND "RefSeq"[Source Database]'
        params = {
            **self.base_params,
            "db": "assembly",
            "term": query,
            "retmax": max_results,
            "retmode": "json",
        }
        try:
            resp = requests.get(f"{NCBI_BASE}/esearch.fcgi", params=params, timeout=30)
            resp.raise_for_status()
            data = resp.json()
            ids = data.get("esearchresult", {}).get("idlist", [])
            logger.info(f"Found {len(ids)} assemblies for {taxon}")
            return ids
        except Exception as e:
            logger.warning(f"NCBI search failed for {taxon}: {e}")
            return []

    def get_assembly_info(self, assembly_ids: list) -> list:
        """Fetch assembly metadata."""
        if not assembly_ids:
            return []
        params = {
            **self.base_params,
            "db": "assembly",
            "id": ",".join(assembly_ids),
            "retmode": "json",
        }
        try:
            resp = requests.get(f"{NCBI_BASE}/esummary.fcgi", params=params, timeout=30)
            resp.raise_for_status()
            data = resp.json()
            results = []
            for uid, doc in data.get("result", {}).items():
                if uid == "uids":
                    continue
                results.append({
                    "assembly_id": uid,
                    "accession": doc.get("assemblyaccession", ""),
                    "organism": doc.get("organism", ""),
                    "assembly_name": doc.get("assemblyname", ""),
                    "genome_size": doc.get("totallength", 0),
                    "gc_percent": doc.get("gcpercent", 0),
                    "assembly_level": doc.get("assemblylevel", ""),
                    "ftp_path": doc.get("ftppath_refseq", ""),
                })
            return results
        except Exception as e:
            logger.warning(f"Assembly info fetch failed: {e}")
            return []

    def download_genome_fasta(self, ftp_path: str, output_dir: Path) -> Optional[Path]:
        """Download genome FASTA from NCBI FTP path."""
        if not ftp_path or ftp_path == "na":
            return None
        https_path = ftp_path.replace("ftp://", "https://")
        assembly_name = ftp_path.split("/")[-1]
        fasta_url = f"{https_path}/{assembly_name}_genomic.fna.gz"
        output_file = output_dir / f"{assembly_name}_genomic.fna.gz"

        if output_file.exists():
            logger.debug(f"Already downloaded: {output_file.name}")
            return output_file

        try:
            resp = requests.get(fasta_url, stream=True, timeout=60)
            resp.raise_for_status()
            with open(output_file, "wb") as f:
                for chunk in resp.iter_content(chunk_size=8192):
                    f.write(chunk)
            logger.info(f"Downloaded: {output_file.name}")
            return output_file
        except Exception as e:
            logger.warning(f"Download failed for {assembly_name}: {e}")
            return None

    def fetch_lab_genomes(
        self,
        output_dir: Path,
        max_per_genus: int = 50,
        max_total: int = 500,
        download_fasta: bool = False,
    ) -> pd.DataFrame:
        """Main method: search and collect LAB genome metadata."""
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        fasta_dir = output_dir / "fasta"
        if download_fasta:
            fasta_dir.mkdir(exist_ok=True)

        all_records = []
        for genus in LAB_GENERA:
            if len(all_records) >= max_total:
                break
            ids = self.search_genomes(genus, max_results=max_per_genus)
            if not ids:
                continue
            infos = self.get_assembly_info(ids[:max_per_genus])
            for info in infos:
                info["genus"] = genus
                info["is_probiotic"] = self._assign_label(info["organism"])
                info["functional_labels"] = self._assign_functional_labels(info["organism"])
                if download_fasta and info["ftp_path"]:
                    fasta_path = self.download_genome_fasta(info["ftp_path"], fasta_dir)
                    info["local_fasta"] = str(fasta_path) if fasta_path else ""
                all_records.append(info)
            time.sleep(0.34)

        df = pd.DataFrame(all_records)
        metadata_path = output_dir / "genome_metadata.csv"
        df.to_csv(metadata_path, index=False)
        logger.info(f"Saved {len(df)} genome records to {metadata_path}")
        return df

    def _assign_label(self, organism: str) -> int:
        """Assign binary probiotic label."""
        organism_lower = organism.lower()
        for known in KNOWN_PROBIOTICS:
            if any(part.lower() in organism_lower for part in known.split()[-2:]):
                return 1
        return 0

    def _assign_functional_labels(self, organism: str) -> str:
        """Assign multi-label functional annotations."""
        organism_lower = organism.lower()
        for known, labels in KNOWN_PROBIOTICS.items():
            if any(part.lower() in organism_lower for part in known.split()[-2:]):
                return "|".join(labels)
        return ""


class PROBIOFetcher:
    """Fetch verified probiotic genome list from PROBIO database."""

    PROBIO_CURATED = [
        ("Lactiplantibacillus plantarum WCFS1", "NC_004567", "gi_survival|adhesion|antagonism"),
        ("Lacticaseibacillus rhamnosus GG", "NC_013198", "gi_survival|adhesion|immunomodulation"),
        ("Lacticaseibacillus casei BL23", "NC_010999", "gi_survival|immunomodulation"),
        ("Lactobacillus acidophilus NCFM", "NC_006814", "gi_survival|adhesion"),
        ("Limosilactobacillus reuteri DSM 20016", "NC_009513", "gi_survival|adhesion|antagonism"),
        ("Bifidobacterium longum NCC2705", "NC_004307", "gi_survival|immunomodulation"),
        ("Bifidobacterium animalis subsp. lactis BB-12", "NC_017217", "gi_survival|adhesion"),
        ("Lactococcus lactis subsp. cremoris MG1363", "NC_009004", "antagonism|safety"),
        ("Streptococcus thermophilus LMG 18311", "NC_006448", "gi_survival|safety"),
        ("Pediococcus acidilactici DSM 20284", "NZ_CP011037", "antagonism|safety"),
    ]

    def get_positive_labels(self) -> pd.DataFrame:
        """Return curated positive-label probiotic strains."""
        records = []
        for strain, accession, labels in self.PROBIO_CURATED:
            records.append({
                "strain_name": strain,
                "accession": accession,
                "is_probiotic": 1,
                "functional_labels": labels,
                "source": "PROBIO_curated",
            })
        return pd.DataFrame(records)


def build_training_manifest(
    output_dir: str = "data/training",
    max_genomes: int = 200,
    download_fasta: bool = False,
) -> pd.DataFrame:
    """Build complete training manifest combining NCBI + PROBIO labels."""
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    logger.info("Fetching NCBI LAB genome metadata...")
    ncbi = NCBIFetcher()
    ncbi_df = ncbi.fetch_lab_genomes(
        output_dir=output_path,
        max_per_genus=20,
        max_total=max_genomes,
        download_fasta=download_fasta,
    )

    logger.info("Loading PROBIO curated positive labels...")
    probio = PROBIOFetcher()
    probio_df = probio.get_positive_labels()

    manifest = ncbi_df.copy()
    for _, row in probio_df.iterrows():
        mask = manifest["accession"].str.contains(
            row["accession"][:8], na=False, regex=False
        )
        if mask.any():
            manifest.loc[mask, "is_probiotic"] = 1
            manifest.loc[mask, "functional_labels"] = row["functional_labels"]

    ncbi_accessions = set(manifest["accession"].str[:8].tolist())
    for _, row in probio_df.iterrows():
        if row["accession"][:8] not in ncbi_accessions:
            manifest = pd.concat([manifest, pd.DataFrame([{
                "accession": row["accession"],
                "organism": row["strain_name"],
                "is_probiotic": 1,
                "functional_labels": row["functional_labels"],
                "source": "PROBIO_curated",
                "genome_size": 0,
                "gc_percent": 0,
            }])], ignore_index=True)

    manifest["strain_id"] = [f"TRAIN_{i:04d}" for i in range(len(manifest))]

    manifest_path = output_path / "training_manifest.csv"
    manifest.to_csv(manifest_path, index=False)
    logger.info(f"Training manifest saved: {manifest_path} ({len(manifest)} strains)")

    return manifest


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    parser = argparse.ArgumentParser(description="Download LAB genome training data")
    parser.add_argument("--output", default="data/training", help="Output directory")
    parser.add_argument("--max-genomes", type=int, default=200, help="Max genomes to fetch")
    parser.add_argument("--download-fasta", action="store_true", help="Download FASTA files")
    args = parser.parse_args()

    manifest = build_training_manifest(
        output_dir=args.output,
        max_genomes=args.max_genomes,
        download_fasta=args.download_fasta,
    )
    print(f"\nManifest summary:\n{manifest['is_probiotic'].value_counts()}")
