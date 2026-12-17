# IPR013902 Analysis

This repository contains scripts and outputs for enumerating the distribution of
InterPro entry `IPR013902`-annotated proteins across fungal UniProtKB reference
proteomes and rendering a hierarchical taxonomy tree for reporting.

For detailed methods, see [METHODS.md](METHODS.md).

> **Update (November 2026).** The original `taxonomy_tree.py` merged proteomes
> of the same species into a single species node. That behaviour was incorrect
> for strain-level proteomes and has been replaced by
> `generate_ipr_taxonomy_tree.py`, which by default keeps proteomes of the same
> species as separate sibling leaves. The counting and sequence-download steps
> are unchanged.

## Data Sources
- UniProtKB release: `2025_04`
- Proteomes stream endpoint: `https://rest.uniprot.org/proteomes/stream`
- UniProtKB search endpoint: `https://rest.uniprot.org/uniprotkb/search`
- Scope: `proteome_type:1` (reference proteomes), `taxonomy_id:4751` (Fungi), InterPro `IPR013902`
- Query date: `2025-10-18`

## Quickstart (Reproduce)
```bash
# 1) Download fungal reference proteomes
curl "https://rest.uniprot.org/proteomes/stream?fields=upid%2Corganism%2Corganism_id%2Cprotein_count%2Cbusco%2Ccpd%2Clineage%2Cmnemonic%2Ccomponents%2Cgenome_assembly%2Cgenome_representation&format=tsv&query=%28%28proteome_type%3A1%29+AND+%28taxonomy_id%3A4751%29%29" > fungal_ref_proteomes.tsv

# 2) Count IPR013902 proteins per proteome (creates fungal_ref_proteomes_with_interpro.tsv)
python add_interpro_counts.py

# 3) Generate taxonomy tree output (default: strains NOT merged)
python generate_ipr_taxonomy_tree.py \
    --input fungal_ref_proteomes_with_interpro.tsv \
    --output IPR013902_taxonomy_tree.txt

# 4) Download the protein sequences behind those counts
python download_all_ipr013902_sequences.py