# Phage recombineering cassette screen — analysis scripts

Bioinformatic scripts for the synteny-based screen used to identify phage
Gam / single-strand annealing recombinase (SSAP) / SSB recombineering cassettes
in *Staphylococcus*, as described in the accompanying manuscript.

The approach: BLASTp a cassette component against NCBI `nr` (restricted to a
taxon), then walk the neighbouring CDSs of each hit's genome to recover the
adjacent cassette genes (a recombinase and SSB flank the Gam anchor).

## Scripts
- **`blastp_search.py`** — run a remote NCBI BLASTp (`qblast`) of a query protein
  against `nr` for a given taxon and save the results as XML. Edit the query
  sequence, taxon (`txid1280` = *S. aureus*, `txid90964` = *Staphylococcus*), and
  output filename inline.
- **`extract_recombinase_ssb_downstream_of_gam_corrected.py`** — parse a BLAST XML
  of Gam hits and, for each, fetch the genome neighbourhood (Entrez) to extract the
  recombinase and SSB encoded downstream of the Gam.
- **`extract_gam_ssb_flanking_recombinase_corrected.py`** — the complementary walk:
  from recombinase hits, recover the flanking Gam and SSB.
- **`count_gam_ssb_combinations_per_recombinase.py`** — tally the Gam/SSB partner
  combinations observed for each recombinase across the hit set.

## Requirements
- Python 3
- [Biopython](https://biopython.org/) (`Bio.Blast`, `Bio.Entrez`)

## Before running
Each script that queries NCBI contains placeholder values that must be filled in:

```python
Entrez.email   = "YOUR_NCBI_EMAIL"     # required by NCBI
Entrez.api_key = "YOUR_NCBI_API_KEY"   # recommended (raises the rate limit)
```

These assignments are repeated several times within each file; replace **every**
occurrence. `blastp_search.py` also has `ENTER_PROTEIN_SEQUENCE` and an output
filename to set.

## Notes
These scripts run against live NCBI services, so results depend on the database
contents at the time of query.
