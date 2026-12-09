# PeptideAtlas human build 607 (January 2026) - source of detected isoforms (step 48)

- Build: "Human 2026-01" (atlas_build_id 607, built 18 Dec 2025, Ensembl 115; see atlas_build.tsv).
- Bulk file: https://peptideatlas.org/builds/human/202601/atlas_build_607.tsv.zip (about 6.8 GB). The PeptideAtlas web site asks automated
  clients to use the bulk files rather than its query pages, so only the members needed were read from this zip by HTTP range requests
  (central directory first, then the compressed member; scripts remotezip_list.py / remotezip_get_parallel.py, kept with the revision notes).
- Downloaded 30 Nov 2026. Members used:
  - protein_identification.tsv: one row per protein (biosequence) and presence level in the build
  - protein_presence_level.tsv: definitions of the presence levels (canonical, noncore-canonical, possibly_distinguished, subsumed, ...)
  - biosequence.tsv: names (UniProt accessions, isoforms as P12345-2) and sequences of the biosequences
  - atlas_build.tsv, biosequence_set.tsv, biosequence_property_set.tsv: build metadata
- Use (code/48_isoforms_ptms_detected.py): an isoform is DETECTED only if its presence level is canonical or noncore-canonical and at least
  two distinct peptides support it; possibly-distinguished isoforms are counted separately; all other levels are not used. Annotated isoforms
  without such evidence (for example, transcript-only isoforms) are never used.
- References: Desiere F et al. Nucleic Acids Res 2006;34:D655-8 (PeptideAtlas); Deutsch EW et al. J Proteome Res 2019;18:4108-16 (HPP MS
  data interpretation guidelines 3.0). PeptideAtlas data are publicly available; cite the build and the papers above.
