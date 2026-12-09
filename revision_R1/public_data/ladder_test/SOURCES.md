# Sources: ladder-calculator test images

Built 2026-12-04. There are 14 images: 7 from YCharOS antibody-characterisation reports (F1000Research) and 7 from Human Protein Atlas (HPA) western blots. All measurements are in `measurements.csv`, and every image has an overlay in `overlays/` so the positions can be checked by eye.

**Licences**
- **YCharOS / F1000Research figures:** CC BY 4.0, as stated in each article's JATS XML (`license` element, https://creativecommons.org/licenses/by/4.0/).
- **HPA images:** CC BY 4.0. The HPA licence page (https://www.proteinatlas.org/about/licence, checked 2026-12-04) says "licensed under the Creative Commons Attribution 4.0 International License for all copyrightable parts of our database". Older HPA releases used CC BY-SA 3.0. Credit: Human Protein Atlas, www.proteinatlas.org.

**Theoretical mass:** the UniProt canonical sequence mass, retrieved from rest.uniprot.org on 2026-12-04.

**How the y positions were measured.** All y values are pixels from the top of the image file in `images/`.
- **Markers (YCharOS):** the centre of the tick mark ("-") printed beside each kDa label. The ladder lane itself is not shown in these figures.
  - Cross-check: in panels 01, 02, 03 and 06, faint prestained-ladder bands are visible along the blot edge. Their profile peaks coincide with the printed ticks within 0–3 px (for example STXBP1: ticks 92/131.5/177/252.5/320 against edge bands 92/133/179/253/320). So the authors' ticks sit on real ladder bands.
- **Markers (HPA):** the intensity-weighted centroid of each ladder band in lane 1, taken from a background-subtracted intensity profile.
  - Each band was matched to a mass using HPA's own ladder annotation on the antibody page. That annotation is given in medium-image pixels; multiplied by 1.6 it is in full-image pixels.
  - Across the 56 HPA markers, our centroid minus HPA's position ranged from -4.3 to +7.5 px (median +2.2 px), so our centroids sit slightly lower than HPA's.
- **Targets:** the intensity-weighted centroid (above half maximum) of the target band in the profile of the target lane.

**Crops.** YCharOS figures are multi-panel. Each test image is one antibody's WB panel, cropped from the downloaded figure 1. The crop includes the kDa labels and the WT/KO header and excludes the Ponceau panel. The crop box is given as (left, top, right, bottom) in the original figure's pixels. HPA images are the unmodified full-size JPGs (`images_western_blot/<n>.jpg`).

---

## 01_PARK7_YCharOS_A0987.png
- **Source:** YCharOS, "A guide to selecting high-performing antibodies for DJ-1 (PARK7) (Q99497) for use in western blot, immunoprecipitation, and immunofluorescence", F1000Research, doi:10.12688/f1000research.182633.1.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/201594/0d39a4bc-b531-4e72-a3db-f8fa8d2463fd_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, row 1, column 4 (antibody A0987). Crop box (687, 53, 894, 354).
- **Lanes:** WT HAP1 (lane 1), PARK7 KO (lane 2). No ladder lane is shown.
- **Ladder:** BLUelf prestained protein ladder (GeneDireX PM008-0500), per Methods; 10% Bis-Tris gel. Labels printed from top to bottom: 72, 42, 24, 15 kDa. All 4 were measured, at their ticks.
- **Target:** PARK7 (DJ-1). Band at y = 213.0 in WT; absent in KO. Predicted band size stated in report: 20 kDa. UniProt: 19.9 kDa.
- **Caveats:**
  - Only 4 labels.
  - The label values 72/42/24/15 are not BLUelf's nominal sizes (245, 180, 135, 100, 75, 63, 48, 35, 25, 20, 17, 11). They may be the authors' apparent sizes on Bis-Tris gels; we take them as printed.
  - The band runs slightly above the 24 label (a fitted mass of about 22–23 kDa).

## 02_CSNK2A1_YCharOS_ab76040.png
- **Source:** YCharOS, "A guide to selecting high-performing antibodies for CSNK2A1 (UniProt ID: P68400) for use in western blot, immunoprecipitation and immunofluorescence", F1000Research, doi:10.12688/f1000research.153243.2.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/170469/3f31863c-97b9-467e-af13-30dcc91c00c2_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, column 1 (ab76040). Crop box (0, 61, 155, 365).
- **Lanes:** WT HAP1, CSNK2A1 KO.
- **Ladder:** BLUelf (GeneDireX PM008-0500), per Methods; 4–20% Tris-Glycine gel. Labels: 130, 75, 48, 35, 20. All 5 were measured at their ticks.
- **Target:** CSNK2A1. y = 165.3; lost in KO. Predicted 45 kDa. UniProt 45.1 kDa.
- **Caveats:** the band is thin and slightly tilted, so the lane-averaged centroid is used.

## 03_STXBP1_YCharOS_ab124920.png
- **Source:** YCharOS, "A guide to selecting high-performing antibodies for STXBP1 (UniProt ID: P61764) ...", F1000Research, doi:10.12688/f1000research.160174.1.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/176020/8135f44d-c8b0-43b5-a0ef-cb0d373beb2b_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, row 1, column 2 (ab124920). Crop box (281, 54, 493, 390).
- **Lanes:** WT U-87 MG, STXBP1 KO.
- **Ladder:** BLUelf (GeneDireX PM008-0500); 4–20% Tris-Glycine gel. Labels: 180, 100, 63, 35, 20. All 5 measured.
- **Target:** STXBP1. y = 170.4; lost in KO. Predicted 67.5 kDa. UniProt 67.6 kDa.
- **Caveats:** labels are sparse between 100 and 35 kDa.

## 04_MSN_YCharOS_MA5-32231.png
- **Source:** YCharOS, "Identification of high-performing antibodies for Moesin for use in Western Blot, immunoprecipitation, and immunofluorescence", F1000Research, doi:10.12688/f1000research.130126.3.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/159517/7c4f2fcb-0437-4aec-bc68-d659904da14f_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, column 1 (MA5-32231). Crop box (0, 36, 137, 399).
- **Lanes:** WT HeLa, MSN KO.
- **Ladder:** not named in the article. The label set 245/135/100/75/63/48/35/25/17 matches BLUelf (GeneDireX), which other YCharOS reports use. All 9 labels measured.
- **Target:** MSN. y = 183.1; lost in KO. Predicted 68 kDa. UniProt 67.8 kDa.
- **Caveats:** the ladder product is inferred, not stated.

## 05_NR3C1_YCharOS_12041.png
- **Source:** YCharOS, "A guide to selecting high-performing antibodies for Glucocorticoid receptor (UniProt ID: P04150) for use in western blot and flow cytometry", F1000Research, doi:10.12688/f1000research.187961.1.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/207440/50aea547-2a5c-402c-93bc-af90d276caa5_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, row 1, column 9 (12041). Crop box (1637, 22, 1826, 368).
- **Lanes:** WT A549, NR3C1 KO.
- **Ladder:** Prime-Step prestained broad range protein ladder (BioLegend 773302), per Methods; 4–20% WedgeWell Tris-Glycine Plus gel. This is a different ladder product and gel from the other YCharOS images. Labels: 270, 175, 130, 95, 66, 52, 37, 30, 16. All 9 measured.
- **Target:** NR3C1. y = 137.4; lost in KO. Predicted 85.7 kDa. UniProt 85.7 kDa.
- **Caveats:**
  - The labels are crowded at the top (270–130 within 41 px).
  - The band runs at about 95–100 kDa, above its theoretical mass. This is a real biological/gel effect, not a measurement error.

## 06_KIF5A_YCharOS_92872.png
- **Source:** YCharOS, "A guide to selecting high-performing renewable antibodies for KIF5A (Q12840) across western blot, immunoprecipitation, and immunofluorescence", F1000Research, doi:10.12688/f1000research.184178.1.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/203297/fc0af0b0-8ca6-4344-a596-a7a8ea56ae96_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, row 1, column 4 (92872). Crop box (1157, 35, 1388, 422).
- **Lanes:** WT U-87 MG, KIF5A KO.
- **Ladder:** BLUelf (GeneDireX PM008-0500); 4–20% Tris-Glycine gel. Labels: 245, 100, 48, 25. All 4 measured at their ticks.
- **Target:** KIF5A. y = 139.5; lost in KO. Predicted 117.3 kDa. UniProt 117.4 kDa.
- **Caveats:**
  - Only 4 widely spaced labels.
  - Faint ladder bands are visible at both edges of the blot but are unlabelled, so they were not used.
  - There are 12 edge bands, at y ≈ 105, 118, 132, 153, 173, 196, 224, 259, 297, 318, 346, 376 (left edge). That matches the 12 BLUelf sizes (245, 180, 135, 100, 75, 63, 48, 35, 25, 20, 17, 11), and the four labelled ticks fall on bands 1, 4, 7 and 9. A denser marker set could therefore be built, but it would rest on that inference.

## 07_PLCG2_YCharOS_55512.png
- **Source:** YCharOS, "A guide to selecting high-performing antibodies for PLC-gamma-2 for use in Western Blot, immunoprecipitation and immunofluorescence", F1000Research, doi:10.12688/f1000research.146156.1.
  - Figure file: https://f1000research-files.f1000.com/manuscripts/160203/890e00ff-5e68-456c-8710-40ce8b7ccdfe_figure1.gif
- **Licence:** CC BY 4.0
- **Figure/panel:** Figure 1, row 2, column 1 (55512). Crop box (0, 708, 247, 1020).
- **Lanes:** WT THP-1 without PMA, WT + PMA, KO without PMA, KO + PMA.
- **Ladder:** BLUelf (GeneDireX PM008-0500); 4–20% Tris-Glycine gel. Labels: 245, 135, 75, 48, 25. All 5 measured.
- **Target:** PLCG2. The strong band in WT + PMA (lane 2) at y = 99.9 is absent in both KO lanes. Predicted 148 kDa. UniProt 147.9 kDa.
- **Caveats:**
  - The WT lane without PMA shows a weaker doublet at the same height, plus lower bands.
  - The target sits just above the 135 tick.

## 08_RHOA_HPA_CAB005052.jpg
- **Source:** HPA, antibody CAB005052, RHOA antibody page: https://www.proteinatlas.org/ENSG00000067560-RHOA/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/5052.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** lane 1 marker, then RT-4, U-251MG, human plasma, liver, tonsil.
- **Ladder:** product not named on the page (older HPA marker). HPA's ladder annotation for this blot gives 229, 112, 84, 48, 32, 27, 17. All 7 measured as bands in lane 1.
- **Target:** RHOA. RT-4 lane band at y = 317.1. HPA: "Single band corresponding to the predicted size"; HPA's band weight annotation is 23 kDa. UniProt 21.8 kDa.
- **Caveats:**
  - The marker lane has an additional unlabelled band at y ≈ 323 that is not in HPA's list; it was omitted.
  - Grainy background.

## 09_PKM_HPA_CAB019421.jpg
- **Source:** HPA, antibody CAB019421, https://www.proteinatlas.org/ENSG00000067225-PKM/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/19421.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** lane 1 marker, then RT-4, U-251MG, plasma, liver, tonsil.
- **Ladder:** product not named. HPA values: 250, 130, 95, 72, 55, 36, 28, 17, 11. These are consistent with the older nomenclature of Thermo PageRuler Plus Prestained, but that is not stated. All 9 measured.
- **Target:** PKM. RT-4 band at y = 132.6. HPA weight annotation 58 kDa. UniProt 57.9 kDa.
- **Caveats:** the 72 kDa marker is faint: a clear dip in the profile, about 12 grey levels deep, that matches HPA's position, but it is barely visible by eye.

## 10_HSP90AA1_HPA_CAB002058.jpg
- **Source:** HPA, antibody CAB002058, https://www.proteinatlas.org/ENSG00000080824-HSP90AA1/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/2058.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** marker, RT-4, U-251MG, plasma, liver, tonsil.
- **Ladder:** HPA values 250, 130, 95, 72, 55, 36, 28, 17, 11. All 9 measured; strong and clean.
- **Target:** HSP90AA1. RT-4 band at y = 79.5. HPA weight annotation 95 kDa. UniProt 84.7 kDa.
- **Caveats:**
  - HSP90 runs above its theoretical mass.
  - The antibody may also detect HSP90AB1, which has a similar mass; HPA calls it a single band.

## 11_MSH2_HPA_CAB009572.jpg
- **Source:** HPA, antibody CAB009572, https://www.proteinatlas.org/ENSG00000095002-MSH2/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/9572.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** marker, RT-4, U-251MG, plasma, liver, tonsil.
- **Ladder:** older HPA marker. HPA values 219, 111, 83, 48, 32, 26, 17. We measured 6.
  - The 48 kDa band was omitted. In a lane with several faint unlabelled bands, it could not be assigned with confidence: the nearest faint band is 6 px from HPA's position.
  - The 32 and 26 kDa bands are faint but each lies within 2.5 px of HPA's position.
  - The very dark blob at y ≈ 349 is the marker band HPA labels 17 kDa.
- **Target:** MSH2. U-251MG band at y = 68.6. HPA weight annotation 113 kDa; the RT-4 band is annotated 111 kDa. UniProt 104.7 kDa.
- **Caveats:**
  - The target is almost level with the 111 marker.
  - The lower ladder is weak.
  - An extra band is present in liver.

## 12_LGALS1_HPA_CAB002157.jpg
- **Source:** HPA, antibody CAB002157, https://www.proteinatlas.org/ENSG00000100097-LGALS1/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/2157.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** marker at x ≈ 20–45, then RT-4, U-251MG, A-431, liver, tonsil, per HPA's lane order. Lane boundaries in this image are not evenly spaced, so treat the lane identity as approximate.
- **Ladder:** older HPA marker. HPA values 230, 110, 82, 49, 32, 26, 18. All 7 measured.
- **Target:** LGALS1. The strong band at y = 377.1 (HPA weight annotation 15 kDa, "single band"). UniProt 14.7 kDa.
- **Caveats:** the target lies **below the lowest marker** (18 kDa at y = 346.8), so this tests extrapolation.

## 13_ENO1_HPA_CAB018614.jpg
- **Source:** HPA, antibody CAB018614, https://www.proteinatlas.org/ENSG00000074800-ENO1/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/18614.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** marker, RT-4, U-251MG, plasma, liver, tonsil.
- **Ladder:** HPA values 250, 130, 95, 72, 55, 36, 28, 17, 11. All 9 measured.
- **Target:** ENO1. RT-4 band at y = 170.3. HPA weight annotation 49 kDa. UniProt 47.2 kDa.
- **Caveats:**
  - The 72 kDa marker is faint: a profile dip about 13 grey levels deep, 4 px above HPA's position.
  - HPA notes additional bands.

## 14_CAD_HPA_HPA065158.jpg
- **Source:** HPA, antibody HPA065158, https://www.proteinatlas.org/ENSG00000084774-CAD/antibody
  - Image: https://www.proteinatlas.org/images_western_blot/65158.jpg
- **Licence:** CC BY 4.0 (HPA)
- **Lanes:** marker (partly cut off at the left edge), RT-4, U-251MG, plasma, liver, tonsil.
- **Ladder:** HPA values 250, 130, 95, 72, 55, 36, 28, 17, 10. All 9 measured.
- **Target:** CAD. RT-4 band at y = 18.5. HPA weight annotation 283 kDa. UniProt 243.0 kDa.
- **Caveats:**
  - The target lies **above the top (250 kDa) marker** and close to the top edge of the image, so this tests upward extrapolation.
  - HPA's own estimate (283) relies on that extrapolation.
