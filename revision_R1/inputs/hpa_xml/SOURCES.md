# hpa_xml: provenance (round 9, 30 Nov 2026)
- `proteinatlas.xml.gz`: Human Protein Atlas v26 full XML, https://www.proteinatlas.org/download/proteinatlas.xml.gz (Last-Modified 20 Nov 2026; 715,522,246 bytes; gzip integrity checked).
  Downloaded 30 Nov 2026: the first 138,829,824 bytes sequentially, the rest by 8 parallel HTTP range requests (server: accept-ranges bytes), concatenated in order.
  `download_parts/` holds the pieces (can be removed once the full file is verified).
- Used by code/45_immunogen_cross_reactivity.py: antibody antigen (PrEST) sequences, western-blot and protein-array validation per antibody. HPA data: CC BY-SA 4.0.
