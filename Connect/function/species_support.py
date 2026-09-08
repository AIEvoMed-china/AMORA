"""Canonical species handling shared by pathway and annotation workflows."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class SpeciesProfile:
    canonical_name: str
    mygene_species: str
    taxid: str
    kegg_code: str
    reactome_code: str
    ensembl_gene_prefix: str


_HUMAN = SpeciesProfile(
    canonical_name="Homo sapiens",
    mygene_species="human",
    taxid="9606",
    kegg_code="hsa",
    reactome_code="HSA",
    ensembl_gene_prefix="ENSG",
)
_MOUSE = SpeciesProfile(
    canonical_name="Mus musculus",
    mygene_species="mouse",
    taxid="10090",
    kegg_code="mmu",
    reactome_code="MMU",
    ensembl_gene_prefix="ENSMUSG",
)
_RAT = SpeciesProfile(
    canonical_name="Rattus norvegicus",
    mygene_species="rat",
    taxid="10116",
    kegg_code="rno",
    reactome_code="RNO",
    ensembl_gene_prefix="ENSRNOG",
)

_ALIASES = {
    "human": _HUMAN,
    "homo sapiens": _HUMAN,
    "hsa": _HUMAN,
    "9606": _HUMAN,
    "mouse": _MOUSE,
    "mus musculus": _MOUSE,
    "mmu": _MOUSE,
    "10090": _MOUSE,
    "rat": _RAT,
    "rattus norvegicus": _RAT,
    "rno": _RAT,
    "10116": _RAT,
}


def species_profile(value, *, default="human") -> SpeciesProfile:
    """Resolve supported aliases without silently turning unknown species into human."""

    key = str(value or default).strip().casefold()
    profile = _ALIASES.get(key)
    if profile is None:
        raise ValueError(
            f"Unsupported species {value!r}. Supported aliases cover Human, Mouse, and Rat."
        )
    return profile


def normalize_species_name(value, *, default="human") -> str:
    return species_profile(value, default=default).canonical_name


def mygene_species(value, *, default="human") -> str:
    return species_profile(value, default=default).mygene_species


def is_human_species(value) -> bool:
    try:
        return species_profile(value).taxid == _HUMAN.taxid
    except ValueError:
        return False


def is_rat_species(value) -> bool:
    try:
        return species_profile(value).taxid == _RAT.taxid
    except ValueError:
        return False


def filter_reactome_rows_for_species(rows, species):
    """Keep only Reactome stable IDs for the explicitly requested species."""
    profile = species_profile(species)
    prefix = f"R-{profile.reactome_code}-".upper()
    return [
        row for row in (rows or [])
        if str(row.get("pathway_id") or row.get("stable_id") or "").upper().startswith(prefix)
    ]
