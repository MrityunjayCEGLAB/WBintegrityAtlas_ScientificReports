# antibody_manual: provenance (created 2026-11-29)


## Downloaded automatically on 2026-11-29 (both CC BY 4.0)

### richardson/  Problematic images in vendor antibody verification data
- Richardson R, David S. Zenodo, version 260825 (25 Aug 2026). doi:10.5281/zenodo.22090940 (concept DOI 10.5281/zenodo.20402475). Licence CC BY 4.0.
- Blog posts: https://reeserichardson.blog/2026/05/28/how-much-of-thermo-fishers-antibody-data-has-been-manipulated/ and https://reeserichardson.blog/2026/08/25/at-least-15-companies-are-selling-antibodies-using-faked-validation-data/
- Files: README.md (3,988 B, md5 263642c17134dd18857d2ec7fb91d320); 260825_catch_all_spreadsheet.csv (5,752,227 B, md5 f2d1606e58afa9509aa335dd76782a1b). These match the Zenodo checksums.
- NOT downloaded: 260825_original_images.zip (526 MB) and 260825_annotated_images.zip (1.09 GB). Same record, same licence. Fetch them only if the images are needed.
- 18,944 data rows (the README says 18,943 images; the extra row is Thermo Fisher). 17,495 unique vendor+catalogue products, 16 vendors. Columns: image_index, vendor, catalog_number, product_title, product_link, original_image_filename, annotated_image_filename, summary, identified_by, first_identified, external_links. There is NO gene, UniProt, RRID or band-size column: the target must be parsed from product_title.

### oga/  Only Good Antibodies (YCharOS knockout-controlled results)
- Open API, no key needed. The site's data-access page (https://onlygoodantibodies.co.uk/data-access/) invites unauthenticated use of these two feeds and sets a fair-use limit of 30 requests/min. Two requests were made.
  - https://onlygoodantibodies.co.uk/api/v1/antibodies/ -> raw/antibodies_p1.json (9,037,750 B; API version 2.8.1; 1,792 antibodies, complete=true)
  - https://onlygoodantibodies.co.uk/api/v1/genes/ -> raw/genes_p1.json (52,167 B; 166 genes)
- Licence: CC BY 4.0. Cite the per-gene report DOI (column report_doi), not the website.
- oga_antibodies_flat.tsv: one row per antibody, WB support counts: supportive 991, limited_support 322, not_supportive 431, not_tested 48. 1,747 rows have a WB figure URL.
- API caveat, verbatim: "The criteria for support in western blot are being re-evaluated. Look at the blot before relying on a western blot result."

## Empty folders, waiting for the author
antibody_registry/, citeab/, abcam/, thermofisher/, proteintech/, cst/, antibodypedia/, email_replies/
vendor_manual_entry_TEMPLATE.tsv: template for transcribing a few product datasheets by hand. Its one example row is marked as an example; delete it before use.

## Antibody Registry full export (2 Dec 2026)
- `antibodies_export.csv` (6 columns: rrid, ab_name, catalog_num, cat_alt, vendor_name, proper_citation; 2,668,130 RRIDs from 4,695 suppliers; 409 MB), downloaded by the author from https://www.antibodyregistry.org/download after logging in (CC0). Redistributed in this repository xz-compressed, because the CSV exceeds GitHub's 100 MB file limit: `revision_R1/inputs/antibody_manual/antibody_registry/antibodies_export.csv.xz` (41.7 MB; MD5 of the compressed file 3fddf58380eeaf4b7ed62edb8e0cd0ad; decompresses with `xz -d` to the original CSV, MD5 63adb526c8b48192a4d0cbb973b2d7d2). Step 57 reads the compressed file directly when the CSV is not present. A current export can be downloaded from the same page.
- `revision_R1/57_antibody_registry_export.py` assigns each record to a gene from its name and writes the per-protein counts to `revision_R1/results/57_antibody_registry/`.
- Validation: 95% of the assignments agree with the curated targets of 3,030 records retrieved through the Registry search interface (step 51a).
